//! Batched single-precision L-BFGS on native wgpu devices.
use super::{AmberModel, COULOMB_CONSTANT, MinimizeOptions, StopReason};
use anyhow::{Context, Result, ensure};
use pollster::block_on;
use wgpu::{Buffer, BufferUsages as Usage, util::DeviceExt};

mod large;

// The fused kernel assigns one lane per atom. Larger models use multiple
// workgroups per frame and never construct a dense pair table.
const FUSED_LIMIT: usize = 256;

/// A single topology and movable mask, shared across independent conformers.
pub struct GpuMinimizer {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    name: String,
    movable: Vec<bool>,
    atoms: Buffer,
    terms: Buffer,
    pairs: Buffer,
    large: Option<large::Topology>,
    cutoff: f32,
    switch: f32,
}

/// Energy and forces at the last accepted iterate. Forces on fixed atoms are zero.
/// Energies exclude interactions within the fixed group and use kJ/mol.
/// GPU force kernels use f32. Coordinates use nm and forces use kJ/mol/nm.
#[derive(Debug)]
pub struct GpuMinimizeResult {
    pub initial_energy: f64,
    pub final_energy: f64,
    pub max_force: f64,
    pub forces: Vec<[f64; 3]>,
    pub steps: usize,
    pub evaluations: usize,
    pub skipped_updates: usize,
    pub reason: StopReason,
}

/// Retain the device and compiled kernels across different topologies.
pub struct GpuContext {
    device: wgpu::Device,
    queue: wgpu::Queue,
    name: String,
    pipelines: std::collections::BTreeMap<(usize, bool), wgpu::ComputePipeline>,
}

enum Pairs {
    Dense(Vec<[f32; 4]>),
    Sparse {
        rows: Vec<Vec<[u32; 4]>>,
        params: Vec<[f32; 4]>,
    },
}

impl GpuContext {
    /// Select a physical adapter. This never falls back to software rendering.
    pub fn new() -> Result<Self> {
        let instance = wgpu::Instance::default();
        let adapter = block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            ..Default::default()
        }))?;
        let info = adapter.get_info();
        ensure!(
            info.device_type != wgpu::DeviceType::Cpu,
            "only software adapter available: {}",
            info.name
        );
        let limits = adapter.limits();
        let (device, queue) = block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            required_limits: wgpu::Limits {
                max_storage_buffer_binding_size: limits.max_storage_buffer_binding_size,
                max_buffer_size: limits.max_buffer_size,
                ..Default::default()
            },
            ..Default::default()
        }))?;
        Ok(Self {
            device,
            queue,
            name: format!("{} ({:?})", info.name, info.backend),
            pipelines: Default::default(),
        })
    }

    /// Compile once for each workgroup width and upload a new topology and mask.
    /// Returned minimizers own handles to the shared device and pipeline.
    pub fn prepare(&mut self, model: &AmberModel, movable: &[bool]) -> Result<GpuMinimizer> {
        let n = model.atom_indices().len();
        ensure!(n > 0 && u32::try_from(n).is_ok(), "invalid atom count {n}");
        ensure!(movable.len() == n, "expected {n} movable flags");
        let mut lists = vec![Vec::<[u32; 8]>::new(); n];
        let mut stiffness = vec![0.0; n];
        // Terms are stored per incident atom, matching the shader's Term layout.
        let mut add = |ids: &[usize], k: f64, reference: f64, period: f32| {
            if !ids.iter().any(|&i| movable[i]) {
                return;
            }
            let mut term = [0u32; 8];
            for (dst, &id) in term.iter_mut().zip(ids) {
                *dst = id as u32;
            }
            term[4..].copy_from_slice(
                &[k as f32, reference as f32, period, ids.len() as f32].map(f32::to_bits),
            );
            for &i in ids {
                lists[i].push(term);
            }
        };
        let bonded = model.bonded();
        for b in bonded.bonds() {
            add(&b.atoms, b.parameter.k, b.parameter.length, 0.0);
            for i in b.atoms {
                if movable[i] {
                    stiffness[i] += 2.0 * b.parameter.k / 3.0;
                }
            }
        }
        for a in bonded.angles() {
            add(&a.atoms, a.parameter.k, a.parameter.angle, 0.0);
        }
        for t in bonded.propers().iter().chain(bonded.impropers()) {
            for p in &t.parameter {
                if p.k != 0.0 {
                    add(&t.atoms, p.k, p.phase, p.periodicity as f32);
                }
            }
        }
        let nb = model.nonbonded();
        let cutoff = nb.options().cutoff as f32;
        let switch = nb.options().switch_distance as f32;
        ensure!(
            cutoff.is_finite() && cutoff > switch && switch > 0.0,
            "cutoff invalid in f32"
        );
        if n > FUSED_LIMIT {
            let mut rows = vec![vec![]; n];
            for exc in nb.exceptions() {
                let [i, j] = exc.atoms;
                let a = &nb.atoms()[i];
                let b = &nb.atoms()[j];
                let p = [
                    a.parameter.radius + b.parameter.radius,
                    (a.parameter.epsilon * b.parameter.epsilon).sqrt() * exc.lj_scale,
                    COULOMB_CONSTANT * a.charge * b.charge * exc.coulomb_scale,
                ];
                large::add_pair(&mut rows, i, j, p);
            }
            let params = nb
                .atoms()
                .iter()
                .map(|a| {
                    [
                        a.parameter.radius as f32,
                        a.parameter.epsilon.sqrt() as f32,
                        a.charge as f32,
                        0.0,
                    ]
                })
                .collect();
            return self.upload(
                movable,
                lists,
                stiffness,
                Pairs::Sparse { rows, params },
                cutoff,
                switch,
                false,
            );
        }
        let mut pairs = vec![[0.0f32; 4]; n * n];
        let mut set_pair = |i: usize, j: usize, lj: f64, elec: f64, mode: f32| {
            if !movable[i] && !movable[j] {
                return;
            }
            let a = &nb.atoms()[i];
            let b = &nb.atoms()[j];
            let eps = (a.parameter.epsilon * b.parameter.epsilon).sqrt() * lj;
            let qq = COULOMB_CONSTANT * a.charge * b.charge * elec;
            let value = if eps == 0.0 && qq == 0.0 {
                [0.0; 4]
            } else {
                [
                    (a.parameter.radius + b.parameter.radius) as f32,
                    eps as f32,
                    qq as f32,
                    mode,
                ]
            };
            pairs[i * n + j] = value;
            pairs[j * n + i] = value;
        };
        for i in 0..n {
            for j in 0..i {
                set_pair(i, j, 1.0, 1.0, 1.0);
            }
        }
        for exc in nb.exceptions() {
            let [i, j] = exc.atoms;
            set_pair(i, j, exc.lj_scale, exc.coulomb_scale, -1.0);
        }
        self.upload(
            movable,
            lists,
            stiffness,
            Pairs::Dense(pairs),
            cutoff,
            switch,
            false,
        )
    }

    pub(crate) fn prepare_mmff(
        &mut self,
        model: &crate::mmff::MmffModel,
        movable: &[bool],
    ) -> Result<GpuMinimizer> {
        use crate::ForceField;
        let n = model.atom_types().len();
        ensure!(
            n > 0 && u32::try_from(n).is_ok() && movable.len() == n,
            "expected a nonempty topology and matching mask"
        );
        let mut lists = vec![Vec::<[u32; 8]>::new(); n];
        let mut stiffness = vec![0.; n];
        let mut add = |ids: &[usize], p: [f64; 4]| {
            if !ids.iter().any(|&i| movable[i]) {
                return;
            }
            let mut term = [0u32; 8];
            for (dst, &id) in term.iter_mut().zip(ids) {
                *dst = id as u32;
            }
            term[4..].copy_from_slice(&p.map(|v| (v as f32).to_bits()));
            for &i in ids {
                lists[i].push(term);
            }
        };
        for &(ids, k, r) in &model.bonds {
            add(&ids, [k, r, 0., 2.]);
            for i in ids {
                if movable[i] {
                    stiffness[i] += k / 3.;
                }
            }
        }
        for a in &model.angles {
            let [i, j, k] = a.ids;
            add(&a.ids, [a.k, a.theta, if a.linear { 1. } else { 0. }, 3.]);
            if !a.linear {
                for (idx, ids) in [a.ids, [k, j, i]].into_iter().enumerate() {
                    if a.coupling[idx] != 0. {
                        add(&ids, [a.coupling[idx], a.lengths[idx], a.theta, 5.]);
                    }
                }
            }
        }
        for &(ids, [a, b, c]) in &model.torsions {
            add(&ids, [a, b, c, 4.]);
        }
        for &(ids, k) in &model.oop {
            add(&ids, [k, 0., 0., 6.]);
        }
        if n > FUSED_LIMIT {
            let mut rows = vec![vec![]; n];
            for &([i, j], p) in &model.pairs {
                if movable[i] || movable[j] {
                    large::add_pair(&mut rows, i, j, p);
                }
            }
            return self.upload(
                movable,
                lists,
                stiffness,
                Pairs::Sparse {
                    rows,
                    params: vec![],
                },
                0.,
                0.,
                true,
            );
        }
        let mut pairs = vec![[0f32; 4]; n * n];
        for &([i, j], [r, e, q]) in &model.pairs {
            if movable[i] || movable[j] {
                let p = [r as f32, e as f32, q as f32, 1.];
                pairs[i * n + j] = p;
                pairs[j * n + i] = p;
            }
        }
        self.upload(movable, lists, stiffness, Pairs::Dense(pairs), 0., 0., true)
    }

    #[allow(clippy::too_many_arguments)]
    fn upload(
        &mut self,
        movable: &[bool],
        lists: Vec<Vec<[u32; 8]>>,
        stiffness: Vec<f64>,
        pairs: Pairs,
        cutoff: f32,
        switch: f32,
        mmff: bool,
    ) -> Result<GpuMinimizer> {
        let n = movable.len();
        // Zero is the cache key for the multi-workgroup pipeline.
        let width = if n > FUSED_LIMIT {
            0
        } else {
            n.next_power_of_two().max(32)
        };
        let pipeline = match self.pipelines.entry((width, mmff)) {
            std::collections::btree_map::Entry::Occupied(entry) => entry.get().clone(),
            std::collections::btree_map::Entry::Vacant(entry) => {
                let device = &self.device;
                let eval = if mmff {
                    include_str!("../mmff/evaluate.wgsl")
                } else {
                    include_str!("gpu/amber.wgsl")
                };
                let template = if width == 0 {
                    include_str!("gpu/large.wgsl")
                } else {
                    include_str!("gpu/minimize.wgsl")
                };
                let source = template
                    .replace("__WIDTH__", &width.to_string())
                    .replace("__EVALUATE__", eval)
                    .replace("__COULOMB__", &format!("{COULOMB_CONSTANT:.12}"));
                let validation = device.push_error_scope(wgpu::ErrorFilter::Validation);
                let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
                    label: Some("MolAR L-BFGS"),
                    source: wgpu::ShaderSource::Wgsl(source.into()),
                });
                let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                    label: Some("MolAR L-BFGS"),
                    layout: None,
                    module: &module,
                    entry_point: Some("minimize"),
                    compilation_options: Default::default(),
                    cache: None,
                });
                if let Some(err) = block_on(validation.pop()) {
                    anyhow::bail!("{err}");
                }
                entry.insert(pipeline).clone()
            }
        };
        let device = &self.device;
        let upload = |label, data: &[u32]| {
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some(label),
                contents: bytemuck::cast_slice(data),
                usage: Usage::STORAGE,
            })
        };
        let limit = device
            .limits()
            .max_storage_buffer_binding_size
            .min(device.limits().max_buffer_size);
        ensure!(
            n as u64 * 16 <= limit
                && lists.iter().map(|l| l.len() as u64).sum::<u64>() * 32 <= limit,
            "atom or bonded term buffer exceeds the device limit of {limit} bytes"
        );
        let mean =
            stiffness.iter().sum::<f64>() / movable.iter().filter(|&&m| m).count().max(1) as f64;
        let mut terms = Vec::new();
        let mut atoms = Vec::new();
        for (i, list) in lists.into_iter().enumerate() {
            let begin = terms.len() as u32;
            terms.extend(list);
            let weight = if stiffness[i] > 0.0 {
                (mean / stiffness[i]).clamp(0.1, 10.0)
            } else {
                1.0
            };
            atoms.push([
                begin,
                terms.len() as u32,
                (weight as f32).to_bits(),
                movable[i] as u32,
            ]);
        }
        if terms.is_empty() {
            terms.push([0; 8]);
        }
        let atoms = upload("atoms", atoms.as_flattened());
        let terms = upload("terms", terms.as_flattened());
        let (pairs, large) = match pairs {
            Pairs::Dense(data) => (upload("pairs", bytemuck::cast_slice(&data)), None),
            Pairs::Sparse { rows, params } => {
                let (data, topology) =
                    large::Topology::new(device, rows, params, stiffness, limit)?;
                (upload("pair rows", data.as_flattened()), Some(topology))
            }
        };
        Ok(GpuMinimizer {
            device: device.clone(),
            queue: self.queue.clone(),
            pipeline,
            name: self.name.clone(),
            movable: movable.to_vec(),
            atoms,
            terms,
            pairs,
            large,
            cutoff,
            switch,
        })
    }
}

impl GpuMinimizer {
    /// Convenience constructor for a single topology. Use [GpuContext] for several.
    pub fn new(model: &AmberModel, movable: &[bool]) -> Result<Self> {
        GpuContext::new()?.prepare(model, movable)
    }

    pub fn adapter_name(&self) -> &str {
        &self.name
    }

    /// Minimize a batch in place. Each frame has its own line search, stopping
    /// condition and history. Input is left unchanged on error. Use max_steps=0
    /// for single-point energies and forces. Fixed coordinates retain all bits.
    pub fn minimize(
        &self,
        frames: &mut [Vec<[f64; 3]>],
        opt: MinimizeOptions,
    ) -> Result<Vec<GpuMinimizeResult>> {
        self.minimize_frames(frames, opt)
    }

    /// The same minimization for borrowed frames, including contiguous
    /// chunks of a caller-owned coordinate buffer.
    pub fn minimize_frames<F: std::ops::DerefMut<Target = [[f64; 3]]>>(
        &self,
        frames: &mut [F],
        opt: MinimizeOptions,
    ) -> Result<Vec<GpuMinimizeResult>> {
        let n = self.movable.len();
        let tol = opt.force_tolerance as f32;
        let disp = opt.max_displacement as f32;
        // The shader reports counters in f32, with at most 80 trials per step.
        ensure!(
            (1..=64).contains(&opt.history)
                && opt.max_steps <= (1 << 24) / 81
                && tol > 0.0
                && (tol * tol).is_finite()
                && disp > 0.0
                && disp.is_finite(),
            "invalid GPU options or evaluation count exceeds exact f32 range"
        );
        if frames.is_empty() {
            return Ok(vec![]);
        }
        if let Some(topology) = &self.large {
            return topology.minimize(self, frames, opt);
        }
        let limits = self.device.limits();
        ensure!(
            frames.len() <= limits.max_compute_workgroups_per_dimension as usize,
            "too many frames"
        );
        let history_bytes = frames.len() as u64 * opt.history as u64 * n as u64 * 32;
        let bytes = (frames.len() * (n + 1) * 32) as u64;
        ensure!(
            bytes.max(history_bytes) <= limits.max_storage_buffer_binding_size,
            "batch exceeds device buffer limit"
        );
        let mut origins = Vec::with_capacity(frames.len());
        let mut input = Vec::with_capacity(frames.len() * (n + 1));
        for (j, frame) in frames.iter().enumerate() {
            ensure!(frame.len() == n, "frame {j} needs {n} atoms");
            // Subtract the f64 centroid before casting. Absolute coordinates
            // in a translated system can otherwise erase bond-length changes.
            let origin: [f64; 3] =
                std::array::from_fn(|k| frame.iter().map(|p| p[k]).sum::<f64>() / n as f64);
            origins.push(origin);
            for pos in frame.iter() {
                let [x, y, z] = std::array::from_fn(|k| (pos[k] - origin[k]) as f32);
                ensure!(
                    x.is_finite() && y.is_finite() && z.is_finite(),
                    "invalid coordinates in frame {j}"
                );
                input.push([x, y, z, 0.0, 0.0, 0.0, 0.0, 0.0]);
            }
            input.push([0.0; 8]);
        }
        let options = [
            n as u32,
            opt.max_steps as u32,
            opt.history as u32,
            0,
            tol.to_bits(),
            disp.to_bits(),
            self.cutoff.to_bits(),
            self.switch.to_bits(),
        ];
        let params = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("minimization options"),
                contents: bytemuck::cast_slice(&options),
                usage: Usage::UNIFORM,
            });
        let state = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("coordinates and gradients"),
                contents: bytemuck::cast_slice(&input),
                usage: Usage::STORAGE | Usage::COPY_SRC,
            });
        let allocate = |size, usage| {
            self.device.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size,
                usage,
                mapped_at_creation: false,
            })
        };
        let history = allocate(history_bytes, Usage::STORAGE);
        let readback = allocate(bytes, Usage::MAP_READ | Usage::COPY_DST);
        let buffers = [
            &params,
            &self.atoms,
            &self.terms,
            &self.pairs,
            &state,
            &history,
        ];
        let entries: Vec<_> = buffers
            .iter()
            .enumerate()
            .map(|(i, b)| wgpu::BindGroupEntry {
                binding: i as u32,
                resource: b.as_entire_binding(),
            })
            .collect();
        let group = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &self.pipeline.get_bind_group_layout(0),
            entries: &entries,
        });
        let mut encoder = self.device.create_command_encoder(&Default::default());
        {
            let mut pass = encoder.begin_compute_pass(&Default::default());
            pass.set_pipeline(&self.pipeline);
            pass.set_bind_group(0, &group, &[]);
            pass.dispatch_workgroups(frames.len() as u32, 1, 1);
        }
        encoder.copy_buffer_to_buffer(&state, 0, &readback, 0, bytes);
        self.queue.submit([encoder.finish()]);
        let slice = readback.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        self.device.poll(wgpu::PollType::wait_indefinitely())?;
        rx.recv().context("missing readback")??;
        let data = slice.get_mapped_range();
        let records: &[[f32; 8]] = bytemuck::cast_slice(&data);
        let mut results = Vec::with_capacity(frames.len());
        for (j, frame) in records.chunks_exact(n + 1).enumerate() {
            ensure!(
                frame.iter().flatten().all(|v| v.is_finite()),
                "nonfinite output in frame {j}"
            );
            let [
                initial_energy,
                final_energy,
                max_force,
                code,
                steps,
                calls,
                skips,
                _,
            ] = frame[n];
            let reason = match code {
                0.0 => StopReason::Converged,
                1.0 => StopReason::StepLimit,
                2.0 => StopReason::LineSearchStalled,
                _ => anyhow::bail!("invalid initial geometry in frame {j}"),
            };
            ensure!(
                calls >= 1.0 && final_energy <= initial_energy,
                "invalid minimization result in frame {j}"
            );
            let forces = frame[..n]
                .iter()
                .map(|a| [-a[4] as f64, -a[5] as f64, -a[6] as f64])
                .collect();
            results.push(GpuMinimizeResult {
                initial_energy: initial_energy.into(),
                final_energy: final_energy.into(),
                max_force: max_force.into(),
                forces,
                steps: steps as usize,
                evaluations: calls as usize,
                skipped_updates: skips as usize,
                reason,
            });
        }
        for (((coords, record), report), origin) in frames
            .iter_mut()
            .zip(records.chunks_exact(n + 1))
            .zip(&results)
            .zip(origins)
        {
            if report.steps == 0 {
                continue;
            }
            for ((p, a), &moving) in coords.iter_mut().zip(record).zip(&self.movable) {
                if moving {
                    *p = std::array::from_fn(|k| a[k] as f64 + origin[k]);
                }
            }
        }
        Ok(results)
    }
}
