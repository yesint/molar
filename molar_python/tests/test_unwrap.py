"""Periodic unwrapping at the Python interface."""

import numpy as np
from pymolar import System

PDB = "molar/tests/protein.pdb"


def _system():
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[2]
    return System(str(root / PDB))


def test_unwrap_connectivity_dims():
    sys = _system()
    prot = sys("protein")
    n = len(prot)
    frags = prot.unwrap_connectivity(0.2)
    assert sum(len(f) for f in frags) == n

    k = n // 2
    whole = np.array(prot[k].pos, copy=True)
    a = np.array(sys.box.get_matrix())[:, 0]

    prot[k].pos = whole + a
    frags_yz = prot.unwrap_connectivity(0.2, dims=[False, True, True])
    assert len(frags_yz) > len(frags)
    assert np.allclose(prot[k].pos, whole + a, atol=1e-4)

    prot.unwrap_connectivity(0.2, dims=[True, False, False])
    assert np.allclose(prot[k].pos, whole, atol=1e-4)


def test_unwrap_simple_dims():
    sys = _system()
    prot = sys("protein")
    prot.unwrap_simple(dims=[True, True, True])
    prot.unwrap_simple()
