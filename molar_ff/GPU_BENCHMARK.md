# GAFF2 minimization on Radeon Rembrandt

On 13 December 2026, MolAR minimized 99 MCP10 peptide conformers in
0.226 s on an AMD Radeon Rembrandt GPU. OpenMM 8.6.1 took 43.56 s on the
same device. The two programs took about 1.1 s each for a 5,360-atom POPC
bilayer. These measurements compare a batch with 99 sequential OpenMM
minimizations and a single large system. The batch result depends strongly
on the GPU driver and per-call overhead.

## Workloads and method

* The cyclic peptide MCP10 has 221 atoms. The benchmark used 99 distinct
  coordinate sets from the existing MCP10 SDF and binary trajectory.
  The SHA-256 digest of the binary input was
  `17f18fe79ba7aaea1240e6b2343553c949931c4d80bcf00affdf020ee8a69cec`.
* The bilayer contained all 40 POPC molecules from
  `charmm_gui_neo/output/sandbox-popc.zip`. The preparation script omitted
  water and ions and retained the original lipid coordinates. All lipids
  interacted in one minimization. This nonperiodic test measures minimizer
  performance and does not model a periodic solvated membrane.

Both engines used the same GAFF2 parameters, Espaloma charges, exclusions,
scaled 1–4 terms, LJ switch from 1.0 to 1.2 nm and shifted-force Coulomb
potential with a cutoff of 1.2 nm. All atoms could move. MolAR exported
the parameters to OpenMM to avoid differences in atom typing and parameter
assignment. The [benchmark instructions](README.md#compare-gpu-minimization-with-openmm)
describe how to run both programs.

MolAR used a release build with eight Rayon threads and Vulkan through
RADV. OpenMM used single precision and OpenCL through Mesa Rusticl 26.2.8.
OpenMM flagged this OpenCL implementation as unsupported. To run it locally,
the test used a temporary OpenCL plugin with the standard 32-bit
`atomic_add` for the interaction counter and limited the reported OpenCL
workgroup size to 256. Rusticl used LLVM 23 built-ins with FP64 enabled.
These compatibility changes were local to the test environment. The
measurements do not predict CUDA performance.

## Timings

All values are wall times in milliseconds. Each process loaded its input
once. GPU setup includes context creation and topology upload. The first
call can also include deferred compilation. The median uses the next three
calls, each starting from the original coordinates.

| Input | Engine | File I/O | Topology preparation | GPU setup | First minimization | Median minimization |
|---|---|---:|---:|---:|---:|---:|
| MCP10 × 99 | MolAR | 1.2 | 62.8 | 166.5 | 306.2 | 226.4 |
| MCP10 × 99 | OpenMM | 66.4 | 10.0 | 313.1 | 40,282.5 | 43,559.2 |
| POPC × 40 | MolAR | 7.8 | 87.7 | 109.5 | 1,160.0 | 1,097.9 |
| POPC × 40 | OpenMM | 148.9 | 253.3 | 383.5 | 1,285.1 | 1,079.9 |

The file and topology columns measure different input stages. MolAR read
the SDF and binary coordinates and generated parameters. OpenMM read
the resulting JSON file and constructed its System. To start from the
original inputs with OpenMM, add MolAR's input and parameter generation
time and the JSON export time of 7.3 ms for MCP10 or 35.3 ms for POPC.
The timings exclude process startup, Python imports and validation.

MolAR used one GPU workgroup per peptide. For the bilayer, 42 workgroups
computed energies and gradients, and the host ran L-BFGS. OpenMM reused
one context across all frames. Timings include coordinate transfers and
retrieval of the resulting coordinates, forces and energies.

| Input | Engine | Repeat 1 | Repeat 2 | Repeat 3 |
|---|---|---:|---:|---:|
| MCP10 × 99 | MolAR | 227.8 | 224.5 | 226.4 |
| MCP10 × 99 | OpenMM | 42,617.4 | 43,559.2 | 44,406.6 |
| POPC × 40 | MolAR | 1,071.9 | 1,097.9 | 1,104.4 |
| POPC × 40 | OpenMM | 1,066.8 | 1,090.2 | 1,079.9 |

A repeat after simplifying the host stiffness calculation gave MolAR medians
of 245.9 ms for MCP10 and 1,153.6 ms for POPC. Both exports contained
identical parameters and initial coordinates. The difference between the
bilayer timings of the two engines is small relative to this variation.

## Numerical checks

Both optimizers used a tolerance of 0.0001 kJ/mol/nm and a limit of 200
iterations. MolAR counts and a separate OpenMM reporter run confirmed
200 iterations for each input frame. MolAR checks the largest atomic force,
while OpenMM uses an RMS criterion. These times measure a fixed iteration
budget. The optimizers can perform different numbers of force evaluations.

The OpenMM Reference platform reproduced MolAR's double-precision starting
energy within 0.000001 kJ/mol and its force vector within a relative
Euclidean error of 3 × 10⁻¹⁵ on the first frame of each system. OpenMM
OpenCL gave relative force errors of 1.7 × 10⁻⁵ and 2.8 × 10⁻⁵, respectively.
The largest starting energy differences were 0.00083 kJ/mol for MCP10 and
144 kJ/mol for POPC. The latter is 0.0025% of the high initial energy.

| System | Initial energy (kJ/mol) | MolAR final energy (kJ/mol) | OpenMM final energy (kJ/mol) |
|---|---:|---:|---:|
| MCP10, median over 99 conformers | 1,997.10 | 1,717.63 | 1,731.78 |
| POPC, one bilayer | 5,737,921.01 | 5,506.24 | 5,842.38 |

MolAR evaluated its final coordinates again in double precision. OpenMM
reported its own final energies. A separate MolAR test with ten translated
copies of the bilayer in one 53,600-atom topology completed four steps and
reduced the energy from 57.38 to 7.32 million kJ/mol.

## Implementation references

[OpenMM's minimization code](https://github.com/openmm/openmm/blob/8.6.1/platforms/common/src/CommonMinimizeKernel.cpp)
uses separate kernels for force evaluation, vector operations and line searches.
[The LAMMPS neighbor list description](https://docs.lammps.org/Developer_par_neigh.html)
explains spatial bins and the displacement criterion for updating candidate
lists. MolAR keeps the large-system line search on the host and uses the
GPU for all force terms.
