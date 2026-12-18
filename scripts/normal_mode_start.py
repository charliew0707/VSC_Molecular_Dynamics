"""
Starting velocities that give every vibrational normal mode the same energy kT.

scripts/add_velocities.py draws Maxwell-Boltzmann atom velocities: in a small cluster
that leaves some modes almost unexcited (a 10 K draw put very little into the dimer's
bonded O-H), so classical MD peak heights reflect the random draw, not the IR
strength. Here every vibration with |freq| > 50 cm^-1 gets kinetic energy kT at t = 0
(at the minimum, so its total energy is kT), with a random sign per mode (fixed seed).
Then peak heights in the dipole spectrum follow the harmonic IR strengths, and the
average temperature over a run is about T. Overall translation and rotation are zero.

Uses the Hessian cached by scripts/harmonic_cavity.py (run that first for the geometry
and method) and writes geometries/<stem>_NM<T>K_s<seed>.xyz. Never overwrites.

Usage (vsc env):
    python scripts/normal_mode_start.py geometries/h2o_N2_hbond_b3lyp_aug-cc-pvdz.xyz \
        b3lyp aug-cc-pvdz 10 [--seed 1]
"""

import argparse
from pathlib import Path

import numpy as np
from ase import Atoms, units
from ase.io import read, write

import harmonic_cavity as hc

REPO = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("geom")
    ap.add_argument("xc")
    ap.add_argument("basis")
    ap.add_argument("T", type=float)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    out = REPO / "geometries" / f"{Path(a.geom).stem}_NM{a.T:g}K_s{a.seed}.xyz"
    if out.exists():
        raise SystemExit(f"{out} exists; not overwriting")
    atoms, H, D, fmax, cache = hc.hessian(a.geom, a.xc, a.basis)
    m = np.repeat(atoms.get_masses() * hc.AMU_ME, 3) ** -0.5        # au
    ev, vec = np.linalg.eigh(m[:, None] * H * m[None, :])
    freq = np.sign(ev) * np.sqrt(np.abs(ev)) * hc.AU_CM
    vib = np.where(np.abs(freq) > 50)[0]
    if len(vib) != len(H) - 6 or (freq[vib] < 0).any():
        raise SystemExit(f"expected {len(H) - 6} real vibrations above 50 cm^-1, got {freq[vib].round(0)}")
    kT = units.kB * a.T / units.Hartree                               # hartree
    rng = np.random.default_rng(a.seed)
    signs = rng.choice([-1.0, 1.0], size=len(vib))
    vdot = sum(s * np.sqrt(2 * kT) * vec[:, i] for s, i in zip(signs, vib))   # mass-weighted velocity, au
    v_au = (m * vdot).reshape(-1, 3)                                 # bohr / au-time
    v = v_au * units.Bohr / (units._aut * units.second)               # A per ASE time unit
    new = Atoms(atoms.get_chemical_symbols(), positions=atoms.positions, cell=atoms.cell, pbc=atoms.pbc)
    new.set_velocities(v)
    ke = new.get_kinetic_energy()
    p = new.get_momenta().sum(0)
    L = np.cross(new.positions - new.get_center_of_mass(), new.get_momenta()).sum(0)
    new.info.update(atoms.info)
    new.info.update(T_K=a.T, seed=a.seed, start="normal modes, kT each", hessian=str(cache.relative_to(REPO)),
                    velocities_by="scripts/normal_mode_start.py")
    write(out, new)
    print(f"wrote {out.relative_to(REPO)}: {len(vib)} modes x kT, KE {ke * 1000:.2f} meV "
          f"(= {len(vib)} kT at {a.T:g} K: {len(vib) * units.kB * a.T * 1000:.2f} meV), "
          f"|P| {np.linalg.norm(p):.1e}, |L| {np.linalg.norm(L):.1e}")


if __name__ == "__main__":
    main()
