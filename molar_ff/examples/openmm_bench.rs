//! Run before tools/benchmark_openmm.py. Both engines use this exact GAFF2 model.
use anyhow::{Context, Result, ensure};
use molar::prelude::*;
use molar_ff::{ApplyCharges, ChargeModel, FFType, amber::*};
use serde_json::json;
use std::time::Instant;

fn ms(t: Instant) -> f64 {
    t.elapsed().as_secs_f64() * 1000.
}

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .context("usage: openmm_bench FILE.sdf FRAMES.bin STEPS REPEATS OUTPUT.json")?;
    let input = args.next().context("frames")?;
    let steps = args.next().context("steps")?.parse::<usize>()?;
    let repeats = args.next().context("repeats")?.parse::<usize>()?;
    let output = args.next().context("output")?;
    ensure!(
        steps > 0 && repeats > 0,
        "positive steps and repeats required"
    );
    let t = Instant::now();
    let mut system = System::from_file(&path)?;
    let n = system.state().coords.len();
    let raw = std::fs::read(input)?;
    ensure!(
        n > 0 && !raw.is_empty() && raw.len() % (24 * n) == 0,
        "invalid coordinate file"
    );
    let frames: Vec<Vec<[f64; 3]>> = raw
        .chunks_exact(24 * n)
        .map(|f| {
            f.chunks_exact(24)
                .map(|p| {
                    std::array::from_fn(|k| {
                        f64::from_le_bytes(p[8 * k..8 * k + 8].try_into().unwrap())
                    })
                })
                .collect()
        })
        .collect();
    let io = ms(t);
    let t = Instant::now();
    system.apply_charges(ChargeModel::Espaloma)?;
    let model = AmberModel::gaff(&system, FFType::Gaff2, NonbondedOptions::default())?;
    let mask = vec![true; n];
    let prep = ms(t);
    let t = Instant::now();
    let mut ctx = GpuContext::new()?;
    let gpu = ctx.prepare(&model, &mask)?;
    let setup = ms(t);
    // Warm up the exact workload. Timings include uploads and readback.
    let opt = MinimizeOptions {
        max_steps: steps,
        force_tolerance: 1e-4,
        ..Default::default()
    };
    let mut times = vec![];
    let mut finals = vec![];
    let mut counts = vec![];
    for r in 0..=repeats {
        let mut batch = frames.clone();
        let t = Instant::now();
        let reports = gpu.minimize(&mut batch, opt)?;
        times.push(ms(t));
        counts.push(reports.iter().map(|r| r.steps).sum::<usize>());
        if r == repeats {
            finals = batch;
        }
    }
    let b = model.bonded();
    let nb = model.nonbonded();
    let before = frames
        .iter()
        .map(|x| model.evaluate(x))
        .collect::<Result<Vec<_>, _>>()?;
    let after = finals
        .iter()
        .map(|x| model.evaluate(x))
        .collect::<Result<Vec<_>, _>>()?;
    let energies =
        |eval: &[AmberEvaluation]| eval.iter().map(|v| v.energy.total()).collect::<Vec<_>>();
    let summary = json!({"adapter":gpu.adapter_name(),"atoms":n,"frames":frames.len(),"steps":steps,
        "io_ms":io,"prep_ms":prep,"gpu_setup_ms":setup,"first_ms":times.remove(0),
        "min_ms":times,"accepted":counts,"initial":energies(&before),"final":energies(&after)});
    println!("{summary}");
    // Export and CPU validation are outside the timed regions.
    let t = Instant::now();
    let data = json!({
        "molar":summary,"coords":frames,"reference_force":before[0].forces,
        "atoms":nb.atoms().iter().zip(system.iter_atoms()).map(|(a,atom)|
            (atom.get_mass(),a.charge,a.parameter.radius,a.parameter.epsilon)).collect::<Vec<_>>(),
        "bonds":b.bonds().iter().map(|x|(x.atoms,x.parameter.length,2.*x.parameter.k)).collect::<Vec<_>>(),
        "angles":b.angles().iter().map(|x|(x.atoms,x.parameter.angle,2.*x.parameter.k)).collect::<Vec<_>>(),
        "torsions":b.propers().iter().chain(b.impropers()).flat_map(|x|x.parameter.iter().map(move |p|
            (x.atoms,p.periodicity,p.phase,p.k))).collect::<Vec<_>>(),
        "cutoff":nb.options().cutoff,"switch":nb.options().switch_distance,"k":COULOMB_CONSTANT,
        "exceptions":nb.exceptions().iter().map(|e|(e.atoms,e.lj_scale,e.coulomb_scale)).collect::<Vec<_>>()
    });
    std::fs::write(output, serde_json::to_vec(&data)?)?;
    println!("export_ms={:.3}", ms(t));
    Ok(())
}
