//! Multiple workgroups evaluate one frame. The host sums energies in f64
//! and runs the same preconditioned L-BFGS and line search as the CPU path.
use super::*;
use crate::amber::{AmberEnergy, EvaluationError, minimize::MinimizeBuffers};
use std::collections::HashMap;

type Point = [f64; 3];

pub(super) fn add_pair(rows: &mut [Vec<[u32; 4]>], i: usize, j: usize, p: Point) {
    let [r, e, q] = p.map(|x| (x as f32).to_bits());
    rows[i].push([j as u32, r, e, q]);
    rows[j].push([i as u32, r, e, q]);
}

pub(super) struct Topology {
    params: Buffer,
    stiffness: Vec<f64>,
}

impl Topology {
    pub(super) fn new(
        device: &wgpu::Device,
        rows: Vec<Vec<[u32; 4]>>,
        mut params: Vec<[f32; 4]>,
        stiffness: Vec<f64>,
        limit: u64,
    ) -> Result<(Vec<[u32; 4]>, Self)> {
        let count = rows.len() + rows.iter().map(Vec::len).sum::<usize>();
        ensure!(
            count as u64 * 16 <= limit && u32::try_from(count).is_ok(),
            "pair rows exceed device limit"
        );
        let mut data = Vec::with_capacity(count);
        data.resize(rows.len(), [0; 4]);
        for (i, row) in rows.into_iter().enumerate() {
            let begin = data.len() as u32;
            let min = row.iter().map(|p| p[0]).min().unwrap_or(u32::MAX);
            let max = row.iter().map(|p| p[0]).max().unwrap_or(0);
            data.extend(row);
            data[i] = [begin, data.len() as u32, min, max];
        }
        // MMFF supplies pair parameters directly.
        if params.is_empty() {
            params.push([0.; 4]);
        }
        let params = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("nonbonded parameters"),
            contents: bytemuck::cast_slice(&params),
            usage: Usage::STORAGE,
        });
        Ok((data, Self { params, stiffness }))
    }

    pub(super) fn minimize<F: std::ops::DerefMut<Target = [Point]>>(
        &self,
        gpu: &GpuMinimizer,
        frames: &mut [F],
        opt: MinimizeOptions,
    ) -> Result<Vec<GpuMinimizeResult>> {
        let n = gpu.movable.len();
        let mut work = Workspace::new(gpu, self)?;
        let mut buffers = MinimizeBuffers::default();
        let mut results = Vec::with_capacity(frames.len());
        let mut output = Vec::with_capacity(frames.len());
        for (index, frame) in frames.iter().enumerate() {
            ensure!(frame.len() == n, "frame {index} needs {n} atoms");
            let mut coords = frame.to_vec();
            let origin: Point =
                std::array::from_fn(|k| frame.iter().map(|p| p[k]).sum::<f64>() / n as f64);
            work.reference.clear();
            let mut failure = None;
            let result = buffers.run(
                &mut coords,
                &gpu.movable,
                opt,
                self.stiffness.iter().copied().enumerate(),
                |p, active, gradient| {
                    if failure.is_some() {
                        return Err(EvaluationError::Overflow);
                    }
                    match work.score(gpu, p, origin, active, gradient) {
                        Ok(score) => score,
                        Err(err) => {
                            failure = Some(err);
                            Err(EvaluationError::Overflow)
                        }
                    }
                },
                |_, _, _| {},
            );
            if let Some(err) = failure {
                return Err(err);
            }
            let r = result.with_context(|| format!("GPU evaluation failed in frame {index}"))?;
            let mut forces = vec![[0.; 3]; n];
            for (i, g) in buffers.final_gradient() {
                forces[i] = g.map(|v| -v);
            }
            results.push(GpuMinimizeResult {
                initial_energy: r.initial_energy.total(),
                final_energy: r.final_energy.total(),
                forces,
                max_force: r.max_force,
                steps: r.steps,
                evaluations: r.evaluations,
                skipped_updates: r.skipped_updates,
                reason: r.reason,
            });
            output.push(coords);
        }
        // Commit only after every initial geometry has passed validation.
        for (frame, coords) in frames.iter_mut().zip(output) {
            frame.copy_from_slice(&coords);
        }
        Ok(results)
    }
}

// Bins include a skin. A cell shares its candidate list among all atoms
// inside it. Each atom appears in at most 27 lists regardless of density.
// Layout: one list offset per atom, then [end offset, atom indices...] per bin.
const SKIN: f32 = 0.1;
fn bins(x: &[[f32; 4]], width: f32) -> Vec<u32> {
    let mut map = HashMap::<[i64; 3], Vec<u32>>::new();
    for (i, p) in x.iter().enumerate() {
        let key = std::array::from_fn(|k| (p[k] as f64 / width as f64).floor() as i64);
        map.entry(key).or_default().push(i as u32);
    }
    let mut data = vec![0; x.len()];
    for (&[a, b, c], atoms) in &map {
        let start = data.len();
        for &i in atoms {
            data[i as usize] = start as u32;
        }
        data.push(0);
        for x in a.saturating_sub(1)..=a.saturating_add(1) {
            for y in b.saturating_sub(1)..=b.saturating_add(1) {
                for z in c.saturating_sub(1)..=c.saturating_add(1) {
                    if let Some(ids) = map.get(&[x, y, z]) {
                        data.extend_from_slice(ids);
                    }
                }
            }
        }
        data[start] = data.len() as u32;
    }
    data
}

struct Workspace {
    input: Buffer,
    cells: Buffer,
    output: Buffer,
    readback: Buffer,
    group: wgpu::BindGroup,
    dispatch: [u32; 2],
    coords: Vec<[f32; 4]>,
    reference: Vec<[f32; 4]>,
}

impl Workspace {
    fn new(gpu: &GpuMinimizer, topology: &Topology) -> Result<Self> {
        let device = &gpu.device;
        let n = gpu.movable.len() as u32;
        let limits = device.limits();
        let groups = n.div_ceil(128);
        let x = groups.min(limits.max_compute_workgroups_per_dimension);
        let y = groups.div_ceil(x);
        ensure!(
            y <= limits.max_compute_workgroups_per_dimension,
            "too many workgroups"
        );
        let opts = [n, x * 128, gpu.cutoff.to_bits(), gpu.switch.to_bits()];
        let options = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("force options"),
            contents: bytemuck::cast_slice(&opts),
            usage: Usage::UNIFORM,
        });
        let alloc = |size, usage| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size,
                usage,
                mapped_at_creation: false,
            })
        };
        let size = n as u64 * 16;
        let cell_size = if gpu.cutoff > 0. {
            n as u64 * 29 * 4
        } else {
            4
        };
        ensure!(
            cell_size
                <= limits
                    .max_storage_buffer_binding_size
                    .min(limits.max_buffer_size),
            "spatial bins exceed device buffer limit"
        );
        let cells = alloc(cell_size, Usage::STORAGE | Usage::COPY_DST);
        let input = alloc(size, Usage::STORAGE | Usage::COPY_DST);
        let output = alloc(size, Usage::STORAGE | Usage::COPY_SRC);
        let readback = alloc(size, Usage::MAP_READ | Usage::COPY_DST);
        let buffers = [
            &options,
            &gpu.atoms,
            &gpu.terms,
            &gpu.pairs,
            &topology.params,
            &input,
            &cells,
            &output,
        ];
        let entries = buffers
            .iter()
            .enumerate()
            .map(|(i, b)| wgpu::BindGroupEntry {
                binding: i as u32,
                resource: b.as_entire_binding(),
            })
            .collect::<Vec<_>>();
        let group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &gpu.pipeline.get_bind_group_layout(0),
            entries: &entries,
        });
        Ok(Self {
            input,
            cells,
            output,
            readback,
            group,
            dispatch: [x, y],
            coords: vec![[0.; 4]; n as usize],
            reference: vec![],
        })
    }

    fn score(
        &mut self,
        gpu: &GpuMinimizer,
        p: &[Point],
        origin: Point,
        active: &[usize],
        gradient: &mut [Point],
    ) -> Result<Result<AmberEnergy, EvaluationError>> {
        for (dst, src) in self.coords.iter_mut().zip(p) {
            for k in 0..3 {
                dst[k] = (src[k] - origin[k]) as f32;
                if !dst[k].is_finite() {
                    return Ok(Err(EvaluationError::Overflow));
                }
            }
        }
        // Check every trial, including backtracking after a rejected step.
        if gpu.cutoff > 0.
            && (self.reference.is_empty()
                || self.coords.iter().zip(&self.reference).any(|(a, b)| {
                    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f32>() >= (0.5 * SKIN).powi(2)
                }))
        {
            let data = bins(&self.coords, gpu.cutoff + SKIN);
            gpu.queue
                .write_buffer(&self.cells, 0, bytemuck::cast_slice(&data));
            self.reference.clone_from(&self.coords);
        }
        gpu.queue
            .write_buffer(&self.input, 0, bytemuck::cast_slice(&self.coords));
        let mut encoder = gpu.device.create_command_encoder(&Default::default());
        {
            let mut pass = encoder.begin_compute_pass(&Default::default());
            pass.set_pipeline(&gpu.pipeline);
            pass.set_bind_group(0, &self.group, &[]);
            pass.dispatch_workgroups(self.dispatch[0], self.dispatch[1], 1);
        }
        encoder.copy_buffer_to_buffer(&self.output, 0, &self.readback, 0, self.output.size());
        gpu.queue.submit([encoder.finish()]);
        let slice = self.readback.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        gpu.device.poll(wgpu::PollType::wait_indefinitely())?;
        rx.recv().context("missing readback")??;
        let data = slice.get_mapped_range();
        let values: &[[f32; 4]] = bytemuck::cast_slice(&data);
        let mut energy = AmberEnergy::default();
        let valid = values
            .iter()
            .all(|v| v[3] < 1e34 && v.iter().all(|x| x.is_finite()));
        // The optimizer uses only the total. The kernel combines terms per lane.
        energy.bonded.bonds = values.iter().map(|v| v[3] as f64).sum();
        for (g, &i) in gradient.iter_mut().zip(active) {
            *g = std::array::from_fn(|k| values[i][k] as f64);
        }
        drop(data);
        self.readback.unmap();
        Ok(if valid {
            Ok(energy)
        } else {
            Err(EvaluationError::Overflow)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neighboring_bins_cover_motion_across_boundaries() {
        let cutoff = 1.2;
        let width = cutoff + SKIN;
        let x = [-2.6, -1.31, -1.29, -0.001, 0.0, 1.29, 1.30, 2.61, 1000.].map(|v| [v, 0., 0., 0.]);
        let data = bins(&x, width);
        assert!(data.len() <= 29 * x.len());
        for (i, p) in x.iter().enumerate() {
            let start = data[i] as usize;
            let ids = &data[start + 1..data[start] as usize];
            for (j, q) in x.iter().enumerate() {
                let hits = ids.iter().filter(|&&id| id == j as u32).count();
                assert!(hits <= 1);
                // Both atoms can move up to half the skin before rebuilding.
                if (p[0] - q[0]).abs() < width {
                    assert_eq!(hits, 1);
                }
            }
        }
    }
}
