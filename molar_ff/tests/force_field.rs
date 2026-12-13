use molar::prelude::*;
use molar_ff::{
    ForceFieldKind::{self, *},
    MinimizeOptions,
};

fn fixture(name: &str) -> (System, Vec<[f64; 3]>) {
    let s = System::from_file(&format!("tests/data/gaff_ref/sdf/{name}.sdf")).unwrap();
    let mut x: Vec<_> = s
        .state()
        .coords
        .iter()
        .map(|p| [p.x as f64, p.y as f64, p.z as f64])
        .collect();
    for (v, d) in x[0].iter_mut().zip([0.001, 0.004, -0.005]) {
        *v += d;
    }
    (s, x)
}

#[test]
fn mmff_reference() {
    // RDKit MMFFGetMoleculeForceField with explicit H, epsilon=1, on
    // the SDF coordinates with atom 0 displaced by (0.01,0.04,-0.05) Å.
    for (name, kind, energy, force) in [
        (
            "Acetamide",
            Mmff94,
            -113.03310357,
            [-686.800157, -1613.342873, -310.415643],
        ),
        (
            "Acetamide",
            Mmff94s,
            -111.09657675,
            [-680.266710, -1674.099772, -53.047939],
        ),
        (
            "Caffeine",
            Mmff94,
            -431.52444858,
            [2142.384459, -3940.366925, 652.262420],
        ),
        (
            "Caffeine",
            Mmff94s,
            -435.18026979,
            [2143.055117, -3941.182989, 792.325969],
        ),
    ] {
        let (s, x) = fixture(name);
        let model = kind.prepare(&s, 1.).unwrap();
        let r = model.evaluate(&x).unwrap();
        assert!(
            (r.energy.total() - energy).abs() < 0.001,
            "{name} {kind:?}: {:?}",
            r.energy
        );
        for (f, want) in r.forces[0].iter().zip(force) {
            assert!((f - want).abs() < 0.04, "{name}: {f} vs {want}");
        }
    }
}

fn fields() -> [ForceFieldKind; 4] {
    [Gaff, Gaff2, Mmff94, Mmff94s]
}

#[test]
fn common_interface_gradient_screening_and_mask() {
    let (s, x) = fixture("Acetaminophen");
    for kind in fields() {
        for e in [0., 0.9, f64::INFINITY, f64::NAN] {
            assert!(kind.prepare(&s, e).is_err());
        }
        let model = kind.prepare(&s, 1.).unwrap();
        let screened = kind.prepare(&s, 4.).unwrap();
        let reference = model.evaluate(&x).unwrap();
        let other = screened.evaluate(&x).unwrap();
        assert_eq!(model.atom_types().len(), x.len());
        assert_eq!(model.equilibrium_bonds().len(), s.iter_bonds().count());
        assert!(
            (reference.energy.nonbonded.coulomb - 4. * other.energy.nonbonded.coulomb).abs() < 1e-8
        );
        assert_eq!(reference.energy.bonded, other.energy.bonded);
        assert_eq!(
            reference.energy.nonbonded.lennard_jones,
            other.energy.nonbonded.lennard_jones
        );
        assert!(model.evaluate(&x[1..]).is_err());
        let mut y = x.clone();
        for i in 0..x.len() {
            for j in 0..3 {
                let h = 1e-7;
                y[i][j] = x[i][j] + h;
                let plus = model.evaluate(&y).unwrap().energy.total();
                y[i][j] = x[i][j] - h;
                let minus = model.evaluate(&y).unwrap().energy.total();
                y[i][j] = x[i][j];
                assert!(((plus - minus) / (2. * h) + reference.forces[i][j]).abs() < 1e-3);
            }
        }
        let mut movable = vec![true; x.len()];
        movable[..3].fill(false);
        let r = model
            .minimize(&mut y, &movable, MinimizeOptions::default())
            .unwrap();
        assert!(r.final_energy.total() < r.initial_energy.total());
        assert_eq!(&x[..3], &y[..3]);
        assert_eq!(
            r.final_energy,
            model.evaluate_movable(&y, &movable).unwrap().energy
        );
    }
}

#[cfg(all(feature = "gpu", not(target_arch = "wasm32")))]
#[test]
#[ignore = "requires a physical GPU"]
fn shared_device_and_mask() -> anyhow::Result<()> {
    let mut ctx = molar_ff::GpuContext::new()?;
    let (s, x) = fixture("Acetaminophen");
    let mut movable = vec![true; x.len()];
    movable[..3].fill(false);
    for kind in fields() {
        let model = kind.prepare(&s, 3.)?;
        let gpu = model.prepare_gpu(&mut ctx, &movable)?;
        let mut batch = vec![x.clone(); 3];
        let reports = gpu.minimize(&mut batch, MinimizeOptions::default())?;
        for (y, r) in batch.iter().zip(reports) {
            assert_eq!(x[..3], y[..3]);
            assert!(r.final_energy < r.initial_energy);
            let cpu = model.evaluate_movable(y, &movable)?;
            assert!((cpu.energy.total() - r.final_energy).abs() < 0.03);
            for (f, g) in cpu.forces[3..]
                .iter()
                .flatten()
                .zip(r.forces[3..].iter().flatten())
            {
                assert!((f - g).abs() < 0.2, "{kind:?}: {f} vs {g}");
            }
        }
    }
    Ok(())
}

#[cfg(all(feature = "gpu", not(target_arch = "wasm32")))]
#[test]
#[ignore = "requires a physical GPU"]
fn multiple_workgroups_preserve_forces_and_batch_semantics() -> anyhow::Result<()> {
    let (unit, coords) = fixture("Ethanol");
    let mut top = Topology::default();
    let mut x = Vec::new();
    for copy in 0..30 {
        let start = x.len();
        for (atom, mut p) in unit.iter_atoms().zip(coords.iter().copied()) {
            top.atoms.push(&Atom::from(&atom));
            p[0] += 0.72 * (copy % 5) as f64;
            p[1] += 0.72 * (copy / 5) as f64;
            x.push(p);
        }
        for bond in unit.iter_bonds() {
            let [a, b] = bond.pair();
            top.bonds
                .push(&Bond::with_order(start + a, start + b, bond.order()));
        }
    }
    assert!(x.len() > 256 && x.len() % 128 != 0);
    let st = State {
        coords: x
            .iter()
            .map(|p| Pos::new(p[0] as Float, p[1] as Float, p[2] as Float))
            .collect(),
        ..Default::default()
    };
    let system = System::new(top, st)?;
    let mut ctx = molar_ff::GpuContext::new()?;
    let mut movable = vec![true; x.len()];
    movable[..12].fill(false);
    for kind in fields() {
        let model = kind.prepare(&system, 1.)?;
        let gpu = model.prepare_gpu(&mut ctx, &movable)?;
        let mut batch = vec![x.clone(), x.clone()];
        batch[1][22][2] += 0.065;
        let initial = batch.clone();
        for max_steps in [0, 20] {
            let reports = gpu.minimize(
                &mut batch,
                MinimizeOptions {
                    max_steps,
                    ..Default::default()
                },
            )?;
            for ((p, start), report) in batch.iter().zip(&initial).zip(reports) {
                if max_steps == 0 {
                    assert_eq!(p, start);
                } else {
                    assert!(report.final_energy < report.initial_energy);
                    assert_eq!(&p[..12], &start[..12]);
                }
                let cpu = model.evaluate_movable(p, &movable)?;
                assert!(
                    (cpu.energy.total() - report.final_energy).abs() < 0.05,
                    "{kind:?} {:?} {}",
                    cpu.energy,
                    report.final_energy
                );
                assert!(report.forces[..12].iter().all(|&f| f == [0.; 3]));
                for (a, b) in cpu.forces[12..]
                    .iter()
                    .flatten()
                    .zip(report.forces[12..].iter().flatten())
                {
                    assert!((a - b).abs() < 0.4, "{kind:?} {a} vs {b}");
                }
            }
        }
        batch[1].fill([0.; 3]);
        let original = batch.clone();
        assert!(
            gpu.minimize(
                &mut batch,
                MinimizeOptions {
                    max_steps: 1,
                    ..Default::default()
                }
            )
            .is_err()
        );
        assert_eq!(batch, original);
    }
    // This cutoff is shorter than the intramolecular 1-4 distances.
    // These pairs still contribute even when the spatial bins omit them.
    use molar_ff::{
        ApplyCharges, ChargeModel, FFType,
        amber::{AmberModel, NonbondedOptions},
    };
    let mut system = system;
    system.apply_charges(ChargeModel::Espaloma)?;
    let model = AmberModel::gaff(
        &system,
        FFType::Gaff2,
        NonbondedOptions {
            cutoff: 0.12,
            switch_distance: 0.10,
        },
    )?;
    let gpu = ctx.prepare(&model, &movable)?;
    let initial = model.evaluate_movable(&x, &movable)?;
    let reports = gpu.minimize(
        &mut [x],
        MinimizeOptions {
            max_steps: 0,
            ..Default::default()
        },
    )?;
    assert!((reports[0].final_energy - initial.energy.total()).abs() < 0.05);
    Ok(())
}
