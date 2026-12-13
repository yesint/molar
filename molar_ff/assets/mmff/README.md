# MMFF94 and MMFF94s sources

The parameter tables compile into the Rust library. The library needs no
external force-field files or RDKit installation.

- The perception, typing, charge and assignment modules in `src/mmff/` adapt
  [Oxidane 0.3.1](https://docs.rs/crate/oxidane/0.3.1/source/src/molecule/forcefield/mmff/).
  They use MolAR connectivity, ring perception, bond orders and atom indices.
- The MMFF94 parameter tables and lookup functions in `src/mmff/params.rs` adapt
  [chemistry_consts 0.4.0](https://docs.rs/crate/chemistry_consts/0.4.0/source/src/mmff.rs).
  The source packages include the [MIT license](LICENSE). The RDKit material
  is covered by the [BSD 3-Clause notice](RDKIT.md). The latter file preserves
  the upstream third-party notices, including notices for unrelated tables
  that MolAR does not include here.
- The MMFF94s overrides come from the [RDKit 2025.09.6 tables](https://github.com/rdkit/rdkit/blob/Release_2025_09_6/Code/ForceField/MMFF/Params.cpp).
  For torsions, compare `defaultMMFFTor` and `defaultMMFFsTor` using the
  canonical central pair, outer pair and torsion type as the key. For
  out-of-plane terms, compare `defaultMMFFOop` and `defaultMMFFsOop` using
  the central atom type and the sorted outer types. The variant checks only
  the keys whose values or presence differ, then uses the common table.

## SHA-256 digests of the source files

```text
c17d5f62a73780b1aca37388238ba6b2b9280c29414fbc93ca592eb0b5afb41c  oxidane-0.3.1.crate
5105a16fa507ccb8d9c396fd2f45ee9655bcd54e2965bcf4696327bf80254119  chemistry_consts-0.4.0.crate
91af3ffd45515712bb787d2c14c4a1c890367fc15e1a71b1d1782a60a0e34b7f  Params.cpp
```
