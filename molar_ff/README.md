# molar_ff

MolAR assigns atom types, partial charges and force-field parameters in Rust.
The `ForceField` trait supports GAFF, GAFF2, MMFF94 and MMFF94s. All four
use the same CPU and GPU minimization interfaces.

## Prepare and minimize a molecule

Supply a molecule with explicit hydrogens, bond orders and formal charges.
Choose `ForceFieldKind::Gaff`, `Gaff2`, `Mmff94` or `Mmff94s` and set the
relative permittivity. Preparation leaves the input system unchanged.

```rust,ignore
use molar::prelude::*;
use molar_ff::{ForceFieldKind, MinimizeOptions};
let sys = System::from_file("ligand.sdf")?;
let model = ForceFieldKind::Mmff94.prepare(&sys, 1.0)?;
let mut xyz: Vec<_> = sys.state().coords.iter()
    .map(|p| [p.x as f64, p.y as f64, p.z as f64]).collect();
let movable = vec![true; xyz.len()];
let report = model.minimize(&mut xyz, &movable, MinimizeOptions::default())?;
println!("{} kJ/mol", report.final_energy.total());
```

The model exposes `atom_types()`, `charges()`, `equilibrium_bonds()`,
`equilibrium_angles()`, `evaluate()` and `evaluate_movable()`. Coordinates
use nm, angles use radians, energies use kJ/mol and forces use kJ/mol/nm.
The mask excludes interactions involving only fixed atoms. For repeated
minimizations, share the model across threads and retain one `model.minimizer()`
per worker. With the `gpu` feature, retain a `GpuContext` and call
`model.prepare_gpu(&mut context, &movable)?.minimize(&mut batch, options)?`.
MolAR selects the GPU kernel from the atom count. Both kernels support fixed atoms.

GAFF and GAFF2 use Espaloma charges and the default Amber cutoff settings.
MMFF uses its own charge model and all eligible intrafragment pairs. See
[MMFF sources and license notices](assets/mmff/README.md). In the shared
energy report, MMFF angles include stretch-bend and impropers contain the
out-of-plane energy. Use `energy.van_der_waals()` for the Lennard-Jones or
buffered 14-7 term.

Relative permittivity must be finite and at least one. It divides only
the electrostatic energy and its force contribution. The model returns
effective charges in elementary charge units, scaled by the reciprocal
square root of the relative permittivity. This uniform screening does
not include a solvation free energy.

## GAFF atom typing

The GAFF implementation assigns [GAFF](https://ambermd.org/antechamber/gaff.html) (General Amber Force Field)
atom types to a molecule, reproducing AmberTools `antechamber`'s `atomtype` perception.

Typing is exposed through the [`ApplyFF`] trait, implemented for any MolAR object that
provides atoms and bonds (`System`, `Topology`, and bound selections):

```rust,ignore
use molar::prelude::*;
use molar_ff::{ApplyFF, FFType};

let mut sys = System::from_file("ligand.sdf")?;
sys.apply_ff(FFType::Gaff)?;               // types the whole system
// or type just a selection (treated as the molecule):
sys.select_bound_mut("resname LIG")?.apply_ff(FFType::Gaff)?;
```

The assigned type is written into each atom's `type_name`.

**Input requirement:** molecules must already carry bond orders (e.g. from an SDF/mol2
file). Inputs without bond orders (PDB/GRO) return an error — `molar_ff` does not perceive
bond orders.

Both GAFF and GAFF2 (`FFType::Gaff2`) are implemented and tested.

## Espaloma partial charges

`ApplyCharges` predicts Espaloma partial charges. This function is always present;
it does not require a Cargo feature. The old `espaloma` feature name remains as an
empty compatibility feature for downstream manifests.

The source network is in `assets/espaloma_charge.onnx`. Production code uses a
reviewed fixed network and generated raw weights. It does not link an ONNX parser or
a general graph executor. See `assets/README.md` for the weight format and the exact
regeneration procedure.

The implementation is suitable for large sparse molecular systems:

- Bond messages use `BondAdjacency` and need `O(E)` graph work. The implementation
  does not create an `n × n` adjacency matrix.
- Hidden-state memory is proportional to the atom count. Two `[n, 128]` buffers are
  live during a message layer.
- Native builds use SIMD matrix kernels. Large row sets also use Rayon tasks. Small
  molecules stay serial to prevent task overhead.
- Temporary neighbor storage is limited to one 512-atom block per active task.

The normal test suite compares raw network output and final charges with the Python
reference and with the full molecule corpus. An ignored 20,000-atom sparse test is
available for release-mode performance checks; the command is in `assets/README.md`.

## Automatic Amber bonded mechanics

`amber::BondedModel::gaff(&source, FFType::Gaff2)` types and parameterizes a molecule
without changing its atoms. It needs no AmberTools installation or parameter files.
Input must have explicit hydrogens and known bond orders. Use `PrepareForFF` first
if connectivity, bond orders, or hydrogens need to be prepared.

```rust,ignore
use molar::prelude::*;
use molar_ff::{FFType, amber::BondedModel};

let sys = System::from_file("ligand.sdf")?;
let model = BondedModel::gaff(&sys, FFType::Gaff2)?;
let positions: Vec<[f64; 3]> = sys.state().coords.iter()
    .map(|p| [p.x as f64, p.y as f64, p.z as f64]).collect();
let result = model.evaluate(&positions)?;
println!("Bonded energy: {} kJ/mol", result.energy.total());
// result.forces contains -dE/dx in kJ/mol/nm.
```

The model includes harmonic bonds and angles, multi-term proper torsions, and
periodic impropers. Coordinates are nm, angles are radians, and energies are
kJ/mol. Amber harmonic energies are `k * displacement²`, without a factor of 1/2.
Torsions use `k * (1 + cos(n * phi - phase))`; `k` includes Amber's IDIVF divisor.

Parameter completion is automatic:

1. Use specific terms, equivalent types, and wildcard terms from the bundled
   GAFF 1.81 or GAFF2 2.2.30 tables.
2. Use the weighted type correspondences in Amber's `PARMCHK.DAT` to find analogues.
3. Where possible, estimate angles from symmetric angles and bond lengths using
   Amber's empirical formula. A zero-stiffness bond with a known equilibrium length
   can use the empirical bond formula. Eligible planar centers can use Amber's
   default improper term.
4. If an interaction still has no parameter, return `BondedError::Unresolved` with
   **all** missing interactions, source atom indices, and types. No partial model or
   silent zero-force placeholder is returned.

Every term carries its resolution method, matched types, score, and source location.
`model.estimated_terms()` lists terms obtained through completion. Estimated values
remain approximations, not new fitted force-field parameters. See
[the parameter and validation notes](assets/amber/README.md) for exact behavior.

`BondedModel::from_typed` uses existing atom types. Its `ParameterPolicy::Automatic`
uses the same completion, while `Strict` permits only direct and wildcard matches.
`AmberParameters::with_frcmod` is an optional import API for existing Amber workflows;
it is not required by the automatic API. A *frcmod* file is just a parameter override
file; Amber's *parmchk2* program contains the parameter-completion logic.

Models also accept bond-complete bound selections. Term and coordinate indices are
local to the model; `atom_indices()` maps them to source indices. Selections that cut
bonds are rejected. Coordinate arrays must use model-local order and be unwrapped;
the evaluator does not apply periodic boundaries. Invalid or undefined geometry
returns an error.

`BondedModel` remains usable on its own. `AmberModel` adds the nonbonded terms and
minimizer described below. Improper topology is inferred from the GAFF/GAFF2
planar-center flags in `PARMCHK.DAT`; arbitrary custom force fields with different
improper topology rules are outside this API's scope.

Tests compare all four energy components and forces with independent OpenMM
reference calculations, check finite-difference gradients, and cover missing-term
errors. A separate coverage audit exercises all 597 molecules in both force fields:

```sh
cargo test -p molar_ff
cargo test -p molar_ff --test amber_bonded automatic_corpus -- --ignored --nocapture
```

## Nonbonded interactions and minimization

`AmberModel::gaff(&source, ff, NonbondedOptions::default())` builds the full cutoff
model. It reads existing partial charges from atoms; call `ApplyCharges` first if
you want Espaloma charges. It does not silently replace supplied charges.

- Lennard-Jones radii (`Rmin/2`) and well depths come from the same bundled GAFF
  tables. Radii add; well depths use the geometric mean. Valid zero-LJ sites are
  preserved. Missing LJ parameters fail construction with source atom indices.
- Pairs separated by one or two bonds are excluded. Pairs whose **shortest** graph
  distance is three bonds have LJ scaled by 1/2 and Coulomb by 1/1.2. These 1–4
  exceptions are counted once and are not cut off or switched.
- Ordinary LJ uses the quintic potential switch from 1.0 to 1.2 nm by default.
  Ordinary Coulomb uses a shifted-force potential, with energy and force zero at
  1.2 nm. Both distances are configurable through `NonbondedOptions`.
- A sparse cell list is rebuilt each evaluation. No quadratic pair matrix is
  allocated, and moved atoms cannot leave a stale neighbor list.
- Coordinates must be unwrapped. This is a **nonperiodic cutoff approximation**,
  with no PME, implicit solvent, reaction field, or bulk dispersion correction.
  It is not equivalent to Amber with a 0.8 nm real-space cutoff plus PME.

```rust,ignore
use molar_ff::{ApplyCharges, ChargeModel, FFType, amber::*};
system.apply_charges(ChargeModel::Espaloma)?;
let model = AmberModel::gaff(&system, FFType::Gaff2, NonbondedOptions::default())?;
let report = model.minimize(&mut positions_nm, &movable, MinimizeOptions::default())?;
```

The L-BFGS optimizer stores its history in movable Cartesian coordinates. It
uses a diagonal preconditioner based on bond stiffness and a weak Wolfe line
search. At the atom displacement limit it accepts a step with sufficient Armijo
decrease. The minimizer caches fixed-atom cells and candidate nonbonded pairs
within a 0.1 nm skin beyond the cutoff. It checks displacement from the list
reference at every trial, including trials that follow a rejected step.
`minimize_observed` provides coordinates and energy after each accepted step.
The result counts evaluations, neighbor-list builds and skipped curvature updates. Every accepted step lowers energy. Fixed atoms exert forces
on movable atoms but never move. Bonded terms, ordinary nonbonded pairs and 1–4
exceptions entirely within the fixed group are not evaluated. Nonbonded neighbour
searches start only from movable atoms. `evaluate_movable(positions, movable)`
uses the same exclusion for external conformation searches; `evaluate` retains
the full-system evaluation. Minimization reports energies with the fixed-group
constant omitted, so energy differences and movable-atom forces remain unchanged. Failed trial evaluations are rejected; forces are not
silently replaced with zero. `StopReason` distinguishes convergence, the step
limit, and a stalled line search. The result reports energy and force at the final
coordinates. The library does not perturb undefined input geometry; callers may
prepare sketch coordinates before minimizing.

See [nonbonded methods and references](assets/amber/NONBONDED.md) for the equations,
literature, and independent OpenMM validation procedure.

## GPU minimization of conformer batches

Enable the optional `gpu` feature on a native build. `GpuContext` selects a physical
wgpu adapter and caches one compute pipeline per workgroup size. Use the same
context to prepare several molecules. Each prepared `GpuMinimizer` holds a copy
of one topology and one movable mask. All frames in a call must have the same
atom order, explicit hydrogens, charge parameters and mask.

```rust,ignore
use molar_ff::amber::{GpuContext, MinimizeOptions, StopReason};

// model is an AmberModel. frames is a Vec<Vec<[f64; 3]>> in nm.
let mut context = GpuContext::new()?;
let movable = vec![true; model.atom_indices().len()];
let gpu = context.prepare(&model, &movable)?;
let options = MinimizeOptions { max_steps: 200, ..Default::default() };
let reports = gpu.minimize(&mut frames, options)?;
for report in &reports {
    if report.reason != StopReason::Converged {
        eprintln!("{:?}, maximum force {}", report.reason, report.max_force);
    }
}
```

For up to 256 atoms, one workgroup minimizes each conformer. This kernel
uses a dense pair table and keeps the L-BFGS history and line search on the
GPU. Each call transfers the coordinates once and returns the coordinates,
energies, forces and stopping information together.

For larger topologies, multiple workgroups evaluate all bonded and nonbonded
terms in one frame. Each thread accumulates the gradient and energy share of
one atom. The host sums energies in double precision and runs the same L-BFGS
optimizer as the CPU implementation. Each trial transfers coordinates and
returns gradients and energy contributions. A batch processes these frames
in sequence and shares the GPU buffers across frames.

For large GAFF systems, the host bins atoms in cells with a width equal to
the cutoff plus a 0.1 nm skin. The GPU checks the atoms in the same and
adjacent cells against the actual cutoff. The host rebuilds the bins when
any atom moves at least half the skin, including during line searches.
Sparse rows store exclusions and scaled 1–4 terms. The latter apply at all
distances. Storage scales linearly for bounded molecular connectivity.
MMFF retains all eligible pairs within each connected molecule, so its
pair storage can still grow quadratically for a large connected molecule.
The device must have enough memory and support each storage buffer size.

Set `max_steps` to zero for single-point evaluation. Fixed coordinates remain
unchanged and fixed atoms have zero reported force. Interactions entirely
within the fixed group contribute no energy. If any initial frame is invalid,
the call returns an error and leaves all input frames unchanged.

The host subtracts each frame's centroid in double precision before converting
coordinates to single precision. The force kernels use single precision. The
CPU and GPU optimizations can reach different local minima from the same
starting coordinates. Check final forces and stopping reasons. A frame that
meets the tolerance in single precision can slightly exceed it when evaluated
in double precision. For a strict force limit, check the returned coordinates
with `AmberModel::evaluate_movable` and refine any frames above the limit.
Use the CPU path for double-precision forces or systems without a supported GPU.
The GPU API returns errors when the adapter or requested batch size is
unsupported. For the small-system kernel, reduce the number of frames per call if the
history buffer exceeds the device limit.

Run the hardware test and a benchmark from the MolAR workspace with these commands.

```bash
cargo test --release -p molar_ff --features gpu --test amber_gpu --test force_field -- --ignored --nocapture
RAYON_NUM_THREADS=8 cargo run --release -p molar_ff --features gpu --example amber_gpu -- \
    molar_ff/tests/data/gaff_ref/sdf/Ibuprofen.sdf 100 1000 5
```

The example accepts an SDF, frame count, step limit, odd number of timing
repetitions and an optional binary coordinate file. Each frame in that file
contains one little-endian f64 XYZ triple in nm for each SDF atom, without a
header. The example uses small deterministic distortions of the SDF if the
file is omitted. Set `AMBER_GPU_DETAILS=1` for per-frame endpoint energies
and a CPU control that rounds the centered input to single precision.
The example reports setup separately. Its GPU timings include host transfers,
synchronization and readback. A separate CPU evaluation checks each returned
geometry outside the timed interval.

### Compare GPU minimization with OpenMM

The `openmm_bench` example reads a topology from SDF and all frames from
the binary format described above. It assigns GAFF2 parameters and Espaloma
charges once, then exports the exact model and input coordinates. The Python
script requires NumPy and OpenMM. It constructs the same switched LJ,
shifted-force Coulomb and scaled 1–4 interactions and checks starting energies
and the first frame's forces against MolAR's double-precision evaluation.

```bash
cargo run --release -p molar_ff --features gpu --example openmm_bench -- \
    molecule.sdf frames.bin 200 3 model.json
python molar_ff/tools/benchmark_openmm.py model.json --platform CUDA
```

Use `--platform OpenCL` for an OpenCL device. To prepare the dry 40-lipid
bilayer with RDKit and NumPy, run the following command and use `popc.sdf`
and `popc.bin` as the two input files.

```bash
python molar_ff/tools/prepare_popc.py ../charmm_gui_neo/output/sandbox-popc.zip popc
```

Both programs report input, topology preparation and GPU setup separately
from the first minimization and subsequent repetitions. MolAR processes
the conformers as a batch. OpenMM reuses one context and minimizes each
frame independently. Compare the medians of `min_ms`. The two optimizers
use different convergence criteria, so the benchmark sets a tight tolerance
and uses the same iteration limit. Check endpoint energies as well as time.
See [the Radeon measurements](GPU_BENCHMARK.md) for the inputs and results.
