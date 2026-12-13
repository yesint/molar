#![cfg(all(feature = "gpu", not(target_arch = "wasm32")))]
use molar::prelude::*;
use molar_ff::{ApplyCharges, ChargeModel, FFType, amber::*};

#[test]
#[ignore = "requires a physical GPU"]
fn batch_energy_forces_and_descent() -> anyhow::Result<()> {
    let mut context = GpuContext::new()?;
    for name in ["Ethanol", "Ibuprofen"] {
        let path = format!("tests/data/gaff_ref/sdf/{name}.sdf");
        let mut system = System::from_file(&path)?;
        system.apply_charges(ChargeModel::Espaloma)?;
        let model = AmberModel::gaff(&system, FFType::Gaff2, NonbondedOptions::default())?;
        let p: Vec<_> = system
            .state()
            .coords
            .iter()
            .map(|p| [p.x as f64, p.y as f64, p.z as f64])
            .collect();
        let mut mask = vec![true; p.len()];
        mask[..2].fill(false);
        let gpu = context.prepare(&model, &mask)?;
        println!("{}", gpu.adapter_name());
        let mut frames = vec![p.clone(); 4];
        for (k, f) in frames.iter_mut().enumerate() {
            for (i, p) in f.iter_mut().enumerate() {
                p[0] += 0.004 * ((k * i) as f64).sin();
            }
        }
        let start = frames.clone();
        let points = gpu.minimize(
            &mut frames,
            MinimizeOptions {
                max_steps: 0,
                ..Default::default()
            },
        )?;
        assert_eq!(frames, start);
        let mut translated = frames.clone();
        for x in translated.iter_mut().flatten().flatten() {
            *x += 1000.0;
        }
        let other = gpu.minimize(
            &mut translated,
            MinimizeOptions {
                max_steps: 0,
                ..Default::default()
            },
        )?;
        for (a, b) in points.iter().zip(other) {
            assert!((a.final_energy - b.final_energy).abs() < 0.001);
        }
        let reports = gpu.minimize(
            &mut frames,
            MinimizeOptions {
                max_steps: 20,
                ..Default::default()
            },
        )?;
        for (j, report) in reports.iter().enumerate() {
            assert_eq!(start[j][..2], frames[j][..2]);
            println!(
                "{name} {j} steps={} {:?} GPU {} -> {}",
                report.steps, report.reason, report.initial_energy, report.final_energy
            );
            let before = model.evaluate_movable(&start[j], &mask)?;
            let after = model.evaluate_movable(&frames[j], &mask)?;
            assert!(after.energy.total() < before.energy.total());
            for (r, reference) in [(&points[j], before), (report, after)] {
                let delta = (reference.energy.total() - r.final_energy).abs();
                let mut err = 0.0f64;
                for i in 2..p.len() {
                    for k in 0..3 {
                        err = err.max((reference.forces[i][k] - r.forces[i][k]).abs());
                    }
                }
                println!("energy error {delta} force error {err}");
                assert!(delta < 0.03 && err < 1.0);
            }
        }
        assert!(context.prepare(&model, &mask[1..]).is_err());
        let fixed = context.prepare(&model, &vec![false; p.len()])?;
        let mut locked = start.clone();
        let stats = fixed.minimize(&mut locked, Default::default())?;
        assert_eq!(locked, start);
        assert!(
            stats.iter().all(|r| r.reason == StopReason::Converged
                && r.final_energy == 0.0
                && r.steps == 0)
        );
        let mut invalid = start.clone();
        invalid[2].fill([0.0; 3]);
        let backup = invalid.clone();
        assert!(gpu.minimize(&mut invalid, Default::default()).is_err());
        assert_eq!(invalid, backup);
        for bad in [0, 65] {
            assert!(
                gpu.minimize(
                    &mut invalid,
                    MinimizeOptions {
                        history: bad,
                        ..Default::default()
                    }
                )
                .is_err()
            );
        }
        let custom = AmberModel::gaff(
            &system,
            FFType::Gaff2,
            NonbondedOptions {
                cutoff: 0.43,
                switch_distance: 0.32,
            },
        )?;
        let all = vec![true; p.len()];
        let full = context.prepare(&custom, &all)?;
        let mut batch = start.clone();
        let report = full.minimize(
            &mut batch,
            MinimizeOptions {
                history: 3,
                max_steps: 100,
                ..Default::default()
            },
        )?;
        for (f, r) in batch.iter().zip(report) {
            let cpu = custom.evaluate(f)?;
            assert!((r.final_energy - cpu.energy.total()).abs() < 0.03);
            assert!(r.evaluations > r.steps);
            assert!(r.final_energy < r.initial_energy);
            let max_f = cpu
                .forces
                .iter()
                .map(|f| f[0].hypot(f[1]).hypot(f[2]))
                .fold(0., f64::max);
            assert!((r.max_force - max_f).abs() < 0.2);
        }
    }
    Ok(())
}
