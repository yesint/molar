#!/usr/bin/env python3
"""Compare OpenMM with the exact GAFF2 model exported by openmm_bench."""
import argparse
import json
import math
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import openmm as mm
from openmm import unit


def build(data):
    system = mm.System()
    bonds = mm.HarmonicBondForce()
    angles = mm.HarmonicAngleForce()
    torsions = mm.PeriodicTorsionForce()
    for ids, length, k in data["bonds"]:
        bonds.addBond(*ids, length, k)
    for ids, angle, k in data["angles"]:
        angles.addAngle(*ids, angle, k)
    for ids, period, phase, k in data["torsions"]:
        torsions.addTorsion(*ids, period, phase, k)

    # LJ uses the built-in switch. Ordinary Coulomb interactions need a
    # shifted force, while scaled 1-4 exceptions have no shift or cutoff.
    lj = mm.NonbondedForce()
    lj.setUseSwitchingFunction(True)
    lj.setSwitchingDistance(data["switch"])
    lj.setUseDispersionCorrection(False)
    coul = mm.CustomNonbondedForce("k*q1*q2*(1/r-2/rc+r/(rc*rc))")
    coul.addGlobalParameter("k", data["k"])
    coul.addGlobalParameter("rc", data["cutoff"])
    coul.addPerParticleParameter("q")
    for force in (lj, coul):
        force.setNonbondedMethod(force.CutoffNonPeriodic)
        force.setCutoffDistance(data["cutoff"])
    atoms = data["atoms"]
    for mass, q, radius, eps in atoms:
        system.addParticle(mass)
        lj.addParticle(0, 2 * radius / 2**(1/6), eps)
        coul.addParticle([q])
    for (i, j), ls, qs in data["exceptions"]:
        _, qi, ri, ei = atoms[i]
        _, qj, rj, ej = atoms[j]
        lj.addException(i, j, qs * qi * qj, (ri + rj) / 2**(1/6), ls * math.sqrt(ei * ej))
        coul.addExclusion(i, j)
    for force in (bonds, angles, torsions, lj, coul):
        system.addForce(force)
    return system


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("--platform", default="CUDA", choices=["CUDA", "OpenCL", "Reference"])
    args = parser.parse_args()
    start = perf_counter()
    data = json.loads(args.model.read_bytes())
    frames = np.asarray(data["coords"])
    ref = data["molar"]
    loaded = perf_counter()
    system = build(data)
    built = perf_counter()
    platform = mm.Platform.getPlatformByName(args.platform)
    props = {} if args.platform == "Reference" else {"Precision": "single", "DeviceIndex": "0"}
    context = mm.Context(system, mm.VerletIntegrator(0.001), platform, props)
    ready = perf_counter()

    def energy(state):
        return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    # Read back positions, forces and energies in both engines. One reusable
    # OpenMM Context performs independent line searches in frame order.
    times = []
    for _ in range(len(ref["min_ms"]) + 1):
        states = []
        t = perf_counter()
        for x in frames:
            context.setPositions(x)
            mm.LocalEnergyMinimizer.minimize(context, 1e-4, ref["steps"])
            states.append(context.getState(getPositions=True, getEnergy=True, getForces=True))
        times.append(1000 * (perf_counter() - t))

    initial = []
    for i, x in enumerate(frames):
        context.setPositions(x)
        state = context.getState(getEnergy=True, getForces=i == 0)
        initial.append(energy(state))
        if i == 0:
            f = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
            relative_force_error = np.linalg.norm(f - data["reference_force"]) / np.linalg.norm(f)
    np.testing.assert_allclose(initial, ref["initial"], rtol=2e-4, atol=0.03)
    if not relative_force_error < 2e-4:
        raise ValueError(f"Relative force error {relative_force_error}")
    final = [energy(s) for s in states]
    if not np.all(np.array(final) < initial):
        raise ValueError("OpenMM did not lower all energies")
    print(json.dumps(dict(
        version=mm.__version__, platform=args.platform,
        properties={k: platform.getPropertyValue(context, k) for k in platform.getPropertyNames()},
        import_ms=1000*(loaded-start), build_ms=1000*(built-loaded), gpu_setup_ms=1000*(ready-built),
        first_ms=times.pop(0), min_ms=times, speedup=median(times)/median(ref["min_ms"]),
        initial_max_delta=float(np.max(np.abs(np.array(initial)-ref["initial"]))),
        relative_force_error=float(relative_force_error), final=final,
        median_delta=float(np.median(np.array(ref["final"])-final)))))


if __name__ == "__main__":
    main()
