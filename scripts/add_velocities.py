"""
Give a starting geometry random thermal velocities, so a run starts moving.

Our runs start from the .xyz geometry with whatever velocities it carries (cboamd
reads it with ASE and does not reset them). Without velocities an optimised cluster
barely moves and its spectrum is empty. This draws Maxwell-Boltzmann velocities at
temperature T (fixed random seed, so it is reproducible), removes overall drift and
rotation, then rescales so the 3N - 6 internal motions carry exactly T
(KE = (3N - 6) kT / 2; with only a few atoms a raw draw can be far off), and writes a
new extended-XYZ file with the momenta in it:

    geometries/<input name>_T<T>K_s<seed>.xyz

In a constant-energy run about half of that kinetic energy flows into potential
energy, so the average temperature settles near T/2. Never overwrites an existing file.

Usage (vsc env):
    python scripts/add_velocities.py geometries/h2o_N2_hbond_b3lyp_ccpvdz.xyz 50
    python scripts/add_velocities.py geometries/h2o_N2_hbond_b3lyp_ccpvdz.xyz 300 --seed 2
"""

import argparse
from pathlib import Path

import numpy as np
from ase import io as aio, units
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation

REPO = Path(__file__).resolve().parent.parent


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xyz")
    ap.add_argument("T", type=float, help="temperature in K")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    src = Path(a.xyz)
    out = src.with_name(f"{src.stem}_T{a.T:g}K_s{a.seed}.xyz")
    if out.exists():
        raise SystemExit(f"{out} exists; not overwriting.")
    atoms = aio.read(src)
    MaxwellBoltzmannDistribution(atoms, temperature_K=a.T, rng=np.random.default_rng(a.seed))
    Stationary(atoms)
    ZeroRotation(atoms)
    dof = 3 * len(atoms) - 6
    atoms.set_momenta(atoms.get_momenta() * np.sqrt(0.5 * dof * units.kB * a.T / atoms.get_kinetic_energy()))
    ekin = atoms.get_kinetic_energy()
    t_now = 2 * ekin / (dof * units.kB)
    atoms.info.update(source=src.name, T_K=a.T, seed=a.seed, T_internal_K=round(t_now, 2),
                      velocities_by="scripts/add_velocities.py")
    aio.write(out, atoms, format="extxyz")
    print(f"wrote {out}  (kinetic energy {ekin * 1000:.2f} meV = {t_now:.1f} K over {dof} internal motions)")


if __name__ == "__main__":
    main()
