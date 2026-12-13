//! Print single-point energies and forces for independent validation.
//! Arguments: kind, dielectric, SDF, little endian f64 XYZ stream (nm), [gpu].
use molar::prelude::*;
use molar_ff::ForceFieldKind;
use serde_json::json;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() < 5 {
        return Err("expected kind, dielectric, SDF and coordinates".into());
    }
    let kind = match args[1].as_str() {
        "mmff94" => ForceFieldKind::Mmff94,
        "mmff94s" => ForceFieldKind::Mmff94s,
        "gaff2" => ForceFieldKind::Gaff2,
        _ => return Err("unknown force field".into()),
    };
    let system = System::from_file(&args[3])?;
    let model = kind.prepare(&system, args[2].parse()?)?;
    let n = model.atom_types().len();
    let bytes = std::fs::read(&args[4])?;
    if n == 0 || bytes.is_empty() || bytes.len() % (24 * n) != 0 {
        return Err("bad frame size".into());
    }
    let frames: Vec<Vec<[f64; 3]>> = bytes
        .chunks_exact(24 * n)
        .map(|f| {
            f.chunks_exact(24)
                .map(|p| {
                    std::array::from_fn(|i| {
                        f64::from_le_bytes(p[8 * i..8 * i + 8].try_into().unwrap())
                    })
                })
                .collect()
        })
        .collect();
    println!(
        "{}",
        json!({"types":model.atom_types(),"charges":model.charges()})
    );
    if args.get(5).is_some_and(|s| s == "gpu") {
        #[cfg(all(feature = "gpu", not(target_arch = "wasm32")))]
        {
            let mut ctx = molar_ff::GpuContext::new()?;
            let gpu = model.prepare_gpu(&mut ctx, &vec![true; n])?;
            for r in gpu.minimize(
                &mut frames.clone(),
                molar_ff::MinimizeOptions {
                    max_steps: 0,
                    ..Default::default()
                },
            )? {
                println!("{}", json!({"energy":r.final_energy,"forces":r.forces}));
            }
            return Ok(());
        }
        #[cfg(not(all(feature = "gpu", not(target_arch = "wasm32"))))]
        return Err("build with --features gpu".into());
    }
    for x in frames {
        let r = model.evaluate(&x)?;
        let b = r.energy.bonded;
        let nb = r.energy.nonbonded;
        let terms = [
            b.bonds,
            b.angles,
            b.propers,
            b.impropers,
            r.energy.van_der_waals(),
            nb.coulomb,
        ];
        println!(
            "{}",
            json!({"energy":r.energy.total(),"forces":r.forces,"terms":terms})
        );
    }
    Ok(())
}
