"""
Exact linear (harmonic) model of molecules + one cavity mode, with the same Hamiltonian
cboamd integrates in e-mode with chi off:

    E(x, q) = E_mol(x) + 1/2 (omega q - lam e.mu(x))^2

Expanding to second order around the molecular minimum (and the relaxed photon,
q0 = lam e.mu0 / omega) gives a (3N+1) x (3N+1) mass-weighted Hessian

    matter-matter   K + lam^2 d d^T        (K = molecular Hessian, d = d(e.mu)/dx)
    matter-photon   -omega lam d
    photon-photon   omega^2

whose eigenvalues are the polariton frequencies. For each eigenmode it also gives its
photon content |c_q|^2 and its IR strength (d(e.mu)/dQ)^2. No anharmonicity and no
thermal motion: what MD should give at very low temperature. Rotations are kept: a
molecule whose dipole is not along the polarization couples through its rotations and
librations too (for a neutral molecule translations do not change the dipole).

Step 1 (single points, cached): Hessian and dipole derivatives by central differences
(0.01 A) with PySCF RKS, saved to results/<mol>/harmonic/<geometry-stem>_<xc>_<basis>.npz.
Step 2 (instant): diagonalise for any lambda, omega_c, polarization.

Usage:
    python scripts/harmonic_cavity.py GEOM.xyz XC BASIS --omega CM [--lam L ...] [--pol x|y|z]
    e.g. python scripts/harmonic_cavity.py geometries/h2o_N2_hbond_b3lyp_aug-cc-pvdz.xyz \
             b3lyp aug-cc-pvdz --omega 3674 --lam 0.05 0.1 0.2
The geometry must be a minimum for the chosen method (check the printed max force).

--dt FS also prints the frequencies MD will show with velocity Verlet at that timestep:
Verlet runs a harmonic mode at w_MD = (2/dt) arcsin(w dt/2), i.e. slightly fast. At
dt = 0.5 fs that is +0.5% (+19 cm^-1) at 3674 but only +1.6 at 1617, so compare O-H
stretches from MD with these, not with the plain harmonic numbers (2026-12-18: the
B3LYP/aug dimer MD matched the corrected numbers within 4 cm^-1, bare and in the cavity).
"""

import argparse
from pathlib import Path

import numpy as np
from ase.io import read

REPO = Path(__file__).resolve().parents[1]
BOHR = 0.529177210903            # A
AMU_ME = 1822.888486             # electron masses per amu
AU_CM = 219474.6313705           # hartree -> cm^-1
C_CM_FS = 2.99792458e-5          # speed of light, cm/fs
DELTA = 0.01                     # A


def single_point(symbols, pos, xc, basis, dm=None):
    from pyscf import dft, gto
    mol = gto.M(atom=list(zip(symbols, pos)), basis=basis, unit="Angstrom", verbose=0)
    mf = dft.RKS(mol)
    mf.xc = xc
    mf.conv_tol = 1e-10
    mf.kernel(dm0=dm)
    if not mf.converged:
        raise RuntimeError("SCF not converged")
    grad = mf.nuc_grad_method().kernel()                         # hartree / bohr
    dip = np.array(mf.dip_moment(unit="AU", verbose=0))           # au
    return grad, dip, mf.make_rdm1()


def hessian(geom, xc, basis):
    atoms = read(geom)
    mol = "h2o_N2" if len(atoms) == 6 else ("h2o" if len(atoms) == 3 else f"N{len(atoms)}")
    cache = REPO / "results" / mol / "harmonic" / f"{Path(geom).stem}_{xc.replace(',', '-')}_{basis}.npz"
    if cache.exists():
        z = np.load(cache)
        return atoms, z["H"], z["D"], float(z["fmax"]), cache
    sym, x0 = atoms.get_chemical_symbols(), atoms.positions.copy()
    g0, _, dm = single_point(sym, x0, xc, basis)
    n = 3 * len(atoms)
    H, D = np.zeros((n, n)), np.zeros((n, 3))
    for k in range(n):
        out = []
        for s in (+1, -1):
            x = x0.copy()
            x.flat[k] += s * DELTA
            g, d, _ = single_point(sym, x, xc, basis, dm)
            out.append((g.ravel(), d))
        h = DELTA / BOHR
        H[k] = (out[0][0] - out[1][0]) / (2 * h)                  # hartree / bohr^2
        D[k] = (out[0][1] - out[1][1]) / (2 * h)                  # au (e)
        print(f"  displacement {k + 1}/{n}", flush=True)
    H = 0.5 * (H + H.T)
    fmax = float(np.abs(g0).max() * 27.211386 / BOHR)            # eV / A
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez(cache, H=H, D=D, fmax=fmax, positions=x0, symbols=np.array(sym), xc=xc, basis=basis)
    return atoms, H, D, fmax, cache


def verlet(freq_cm, dt_fs):
    """Frequency (cm^-1) velocity Verlet with timestep dt_fs gives a harmonic mode of freq_cm."""
    w = 2 * np.pi * C_CM_FS * np.asarray(freq_cm, float)
    return 2 / dt_fs * np.arcsin(np.clip(w * dt_fs / 2, -1, 1)) / (2 * np.pi * C_CM_FS)


def polaritons(atoms, H, D, lam, omega_cm, pol):
    m = np.repeat(atoms.get_masses() * AMU_ME, 3) ** -0.5
    d = (D @ pol) * m                                             # mass-weighted d(e.mu)/dx
    w = omega_cm / AU_CM
    n = len(d)
    A = np.zeros((n + 1, n + 1))
    A[:n, :n] = m[:, None] * H * m[None, :] + lam ** 2 * np.outer(d, d)
    A[:n, n] = A[n, :n] = -w * lam * d
    A[n, n] = w ** 2
    ev, vec = np.linalg.eigh(A)
    freq = np.sign(ev) * np.sqrt(np.abs(ev)) * AU_CM
    photon = vec[n] ** 2
    # IR strength of each mode along pol: the molecular dipole change per unit amplitude
    ir = (d @ vec[:n]) ** 2
    return freq, photon, ir


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("geom")
    ap.add_argument("xc")
    ap.add_argument("basis")
    ap.add_argument("--omega", type=float, required=True, help="cavity frequency, cm^-1")
    ap.add_argument("--lam", type=float, nargs="+", default=[0.05, 0.1, 0.2])
    ap.add_argument("--pol", default="x")
    ap.add_argument("--show", type=float, default=0.02, help="list modes with photon content above this")
    ap.add_argument("--dt", type=float, help="MD timestep (fs): also print what velocity Verlet will show")
    a = ap.parse_args()
    pol = np.eye(3)["xyz".index(a.pol)]
    atoms, H, D, fmax, cache = hessian(a.geom, a.xc, a.basis)
    print(f"{a.geom}  {a.xc}/{a.basis}  max force {fmax:.4f} eV/A  (cache {cache.relative_to(REPO)})")
    f0, ph0, ir0 = polaritons(atoms, H, D, 0.0, a.omega, pol)
    vib = [(round(f), i) for f, p, i in zip(f0, ph0, ir0) if f > 50 and p < 0.5]
    print("  no cavity, modes > 50 cm^-1 (freq, IR strength along pol, relative):")
    top = max(i for _, i in vib)
    print("   ", ", ".join(f"{f} ({i / top:.2f})" for f, i in vib))
    for lam in a.lam:
        f, ph, ir = polaritons(atoms, H, D, lam, a.omega, pol)
        rows = [(fr, p) for fr, p in zip(f, ph) if p > a.show]
        print(f"  lam = {lam:<5g} omega_c = {a.omega:.0f}:  "
              + ", ".join(f"{fr:.0f} ({p:.2f})" for fr, p in rows) + "   [freq (photon fraction)]")
        if a.dt:
            print(f"      MD at dt = {a.dt:g} fs (Verlet): "
                  + ", ".join(f"{verlet(fr, a.dt):.0f}" for fr, _ in rows))
    if a.dt:
        print(f"  no cavity, MD at dt = {a.dt:g} fs (Verlet): "
              + ", ".join(f"{verlet(f, a.dt):.0f}" for f, _ in vib))


if __name__ == "__main__":
    main()
