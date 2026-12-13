//! Run with --release --features gpu. The optional binary input is a sequence
//! of frames in SDF atom order (little-endian f64 triples in nm).
use anyhow::{Context, Result, ensure};
use molar::prelude::*;
use molar_ff::{ApplyCharges, ChargeModel, FFType, amber::*};
use rayon::prelude::*;
use std::time::Instant;

fn median(mut t: Vec<f64>) -> f64 {
    t.sort_by(f64::total_cmp);
    (t[t.len() / 2] + t[(t.len() - 1) / 2]) * 0.5
}
fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .context("usage: amber_gpu FILE.sdf FRAMES STEPS REPEATS [coordinates.bin]")?;
    let count: usize = args.next().context("frames")?.parse()?;
    let steps = args.next().context("steps")?.parse()?;
    let repeats: usize = args.next().context("repeats")?.parse()?;
    ensure!(
        count > 0 && repeats > 0 && repeats % 2 == 1,
        "positive batch and odd repeat count required"
    );
    let mut system = System::from_file(&path)?;
    system.apply_charges(ChargeModel::Espaloma)?;
    let model = AmberModel::gaff(&system, FFType::Gaff2, NonbondedOptions::default())?;
    let positions: Vec<_> = system
        .state()
        .coords
        .iter()
        .map(|p| [p.x as f64, p.y as f64, p.z as f64])
        .collect();
    let n = positions.len();
    let mask = vec![true; n];
    let mut frames = vec![positions; count];
    if let Some(input) = args.next() {
        let data = std::fs::read(input)?;
        ensure!(
            data.len() % (24 * n) == 0 && data.len() >= 24 * n * count,
            "invalid coordinate file length"
        );
        for (src, dst) in data
            .chunks_exact(8)
            .zip(frames.iter_mut().flatten().flatten())
        {
            *dst = f64::from_le_bytes(src.try_into()?);
        }
    } else {
        // Reproducible small distortions for bundled structures without trajectories.
        for (j, f) in frames.iter_mut().enumerate() {
            for (i, p) in f.iter_mut().enumerate() {
                p[0] += 0.003 * ((j * i) as f64).sin();
            }
        }
    }
    let opt = MinimizeOptions {
        max_steps: steps,
        ..Default::default()
    };
    let t = Instant::now();
    let mut context = GpuContext::new()?;
    let first = context.prepare(&model, &mask)?;
    let setup = t.elapsed().as_secs_f64() * 1000.;
    let t = Instant::now();
    let gpu = context.prepare(&model, &mask)?;
    let prepare = t.elapsed().as_secs_f64() * 1000.;
    drop(first);
    println!(
        "adapter={} setup_ms={setup:.3} prepare_ms={prepare:.3} threads={} atoms={n} frames={count} steps={steps} repeats={repeats}",
        gpu.adapter_name(),
        rayon::current_num_threads()
    );
    let mut cpu = model.minimizer();
    let mut serial = vec![];
    let mut parallel = vec![];
    let mut device = vec![];
    // Warm up both implementations before measuring. Time the entire GPU call,
    // including the transfers and host wait, without the common input clone.
    let mut warm = frames.clone();
    gpu.minimize(&mut warm, opt)?;
    cpu.minimize_observed(&mut frames[0].clone(), &mask, opt, |_, _, _| {})?;
    for r in 0..repeats {
        let mut a = frames.clone();
        let mut b = frames.clone();
        let mut c = frames.clone();
        let t = Instant::now();
        let result = gpu.minimize(&mut a, opt)?;
        device.push(t.elapsed().as_secs_f64() * 1000.);
        let t = Instant::now();
        let baseline = b
            .iter_mut()
            .map(|f| cpu.minimize_observed(f, &mask, opt, |_, _, _| {}))
            .collect::<Result<Vec<_>, _>>()?;
        serial.push(t.elapsed().as_secs_f64() * 1000.);
        let t = Instant::now();
        c.par_iter_mut().try_for_each_init(
            || model.minimizer(),
            |min, f| {
                min.minimize_observed(f, &mask, opt, |_, _, _| {})
                    .map(|_| ())
            },
        )?;
        parallel.push(t.elapsed().as_secs_f64() * 1000.);
        ensure!(b == c, "CPU implementations disagree");
        if r == 0 {
            let mut energy_error = 0f64;
            let mut force_error = 0f64;
            let mut differences = vec![];
            let mut cpu_steps = 0;
            let mut gpu_steps = 0;
            let mut converged = [0; 2];
            let mut stalled = [0; 2];
            let mut higher = 0;
            let mut max_force = 0.0f64;
            let details = std::env::var_os("AMBER_GPU_DETAILS").is_some();
            for (j, ((f, g), c)) in a.iter().zip(result).zip(baseline).enumerate() {
                let check = model.evaluate(f)?;
                let energy = check.energy.total();
                higher += usize::from(energy > c.initial_energy.total() + 1e-5);
                energy_error = energy_error.max((energy - g.final_energy).abs());
                for (u, v) in check.forces.iter().flatten().zip(g.forces.iter().flatten()) {
                    force_error = force_error.max((u - v).abs());
                }
                max_force = max_force.max(
                    check
                        .forces
                        .iter()
                        .map(|x| x[0].hypot(x[1]).hypot(x[2]))
                        .fold(0., f64::max),
                );
                let delta = energy - c.final_energy.total();
                if details {
                    // Isolate sensitivity of the f64 optimization to rounding
                    // the starting coordinates alone. Exclude from timings.
                    let center: [f64; 3] = std::array::from_fn(|k| {
                        frames[j].iter().map(|p| p[k]).sum::<f64>() / n as f64
                    });
                    let mut rounded = frames[j]
                        .iter()
                        .map(|p| {
                            std::array::from_fn(|k| (p[k] - center[k]) as f32 as f64 + center[k])
                        })
                        .collect::<Vec<_>>();
                    let control = model.minimize(&mut rounded, &mask, opt)?;
                    println!(
                        "frame={j} cpu={:.6} gpu_rescored={energy:.6} gpu_minus_cpu={delta:.6} rounded_start_cpu={:.6} cpu_steps={} gpu_steps={} gpu_force={:.6}",
                        c.final_energy.total(),
                        control.final_energy.total(),
                        c.steps,
                        g.steps,
                        g.max_force
                    );
                }
                differences.push(delta.abs());
                cpu_steps += c.steps;
                gpu_steps += g.steps;
                for (j, status) in [c.reason, g.reason].iter().enumerate() {
                    converged[j] += usize::from(*status == StopReason::Converged);
                    stalled[j] += usize::from(*status == StopReason::LineSearchStalled);
                }
            }
            println!(
                "cpu_steps={cpu_steps} gpu_steps={gpu_steps} converged_cpu_gpu={converged:?} stalled_cpu_gpu={stalled:?} energy_increases={higher} max_final_force={max_force:.5}"
            );
            println!(
                "max_energy_error={energy_error:.6} max_force_component_error={force_error:.6} max_endpoint_delta={:.6} median_endpoint_delta={:.6}",
                differences.iter().copied().fold(0., f64::max),
                median(differences)
            );
        }
    }
    println!("single_ms={serial:?} parallel_ms={parallel:?} gpu_ms={device:?}");
    let a = median(serial);
    let b = median(parallel);
    let c = median(device);
    println!(
        "median_ms single={a:.3} parallel={b:.3} gpu={c:.3} speedup_single={:.2} speedup_parallel={:.2} frames_per_second={:.1}",
        a / c,
        b / c,
        1000. * count as f64 / c
    );
    Ok(())
}
