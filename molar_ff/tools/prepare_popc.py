#!/usr/bin/env python3
"""Extract the dry bilayer from charmm_gui_neo/output/sandbox-popc.zip."""
import argparse
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from rdkit import Chem


def popc(itp):
    # This particular ITP supplies connectivity but no chemical bond orders.
    # Choose one resonance form of the phosphate and retain every hydrogen.
    double = [{"C29", "C210"}, {"C21", "O22"}, {"C31", "O32"}, {"P", "O13"}]
    mol = Chem.RWMol()
    names = []
    section = None
    for line in itp.splitlines():
        line = line.split(";")[0].strip()
        if line.startswith("["):
            section = line.strip("[] ")
        elif line:
            fields = line.split()
            if section == "atoms":
                name = fields[4]
                names.append(name)
                atom = Chem.Atom(name[0])
                atom.SetFormalCharge({"N": 1, "O14": -1}.get(name, 0))
                mol.AddAtom(atom)
            elif section == "bonds":
                i, j = int(fields[0])-1, int(fields[1])-1
                order = Chem.BondType.DOUBLE if {names[i], names[j]} in double else Chem.BondType.SINGLE
                mol.AddBond(i, j, order)
    Chem.SanitizeMol(mol)
    if len(names) != 134 or any(a.GetNumImplicitHs() for a in mol.GetAtoms()):
        raise ValueError("Expected the explicit-hydrogen POPC template")
    return mol, names


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("prefix", type=Path)
    args = parser.parse_args()
    with ZipFile(args.archive) as z:
        mol, names = popc(z.read("top/POPC.itp").decode())
        gro = z.read("system.gro").decode().splitlines()[2:-1]
    lipids = [line for line in gro if line[5:10].strip() == "POPC"]
    if names * 40 != [line[10:15].strip() for line in lipids]:
        raise ValueError("Expected 40 POPC residues in ITP atom order")
    xyz = np.array([line[20:].split()[:3] for line in lipids], dtype="<f8")
    assembly = mol
    for _ in range(39):
        assembly = Chem.CombineMols(assembly, mol)
    conf = Chem.Conformer(len(xyz))
    conf.SetPositions(10 * xyz)  # SDF uses angstroms. The binary input uses nm.
    assembly.AddConformer(conf)
    Chem.MolToMolFile(assembly, str(args.prefix.with_suffix(".sdf")))
    xyz.tofile(args.prefix.with_suffix(".bin"))


if __name__ == "__main__":
    main()
