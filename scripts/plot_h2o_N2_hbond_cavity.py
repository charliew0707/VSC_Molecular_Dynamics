"""
H-bonded water dimer (B3LYP/aug-cc-pVDZ, normal-mode starts) in a cavity at the bonded
O-H: MD IR spectra against the exact linear model.

Runs: `aug` mode of scripts/campaigns/h2o_N2_hbond_dimer.sh (2026-12-18), 4000 steps,
dt = 0.5 fs, chi off, relaxed photon start, x = O...O axis = cavity polarization.
The linear model (scripts/harmonic_cavity.py, cached Hessian) is shown at the frequency
velocity Verlet gives at dt = 0.5 fs (harmonic_cavity.verlet), stick height = its IR
strength along x relative to the bare bonded O-H.

Writes results/h2o_N2/2026-12-17_hbond_dimer/cavity_aug_NM.png and peaks_aug_NM.csv.

Usage:
    python scripts/plot_h2o_N2_hbond_cavity.py
"""

import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from harmonic_cavity import hessian, polaritons, verlet          # noqa: E402
from spectrum_xyz import load, spectrum                          # noqa: E402

CAMPAIGN = "2026-12-17_hbond_dimer"
RUNS = REPO / "runs" / "h2o_N2" / CAMPAIGN
OUT = REPO / "results" / "h2o_N2" / CAMPAIGN
GEOM = REPO / "geometries" / "h2o_N2_hbond_b3lyp_aug-cc-pvdz.xyz"
OMEGA = 3674.0
SERIES = [  # (run, lambda, label, colour)
    ("pyscf_hbond_b3lyp_aug_NM10K_bare", 0.0, "no cavity, 10 K", "#4a4a4a"),
    ("pyscf_cav_w3674_lam0.1_hbond_b3lyp_aug_NM10K", 0.1, "cavity 3674, λ = 0.1", "#2a78d6"),
    ("pyscf_cav_w3674_lam0.2_hbond_b3lyp_aug_NM10K", 0.2, "cavity 3674, λ = 0.2", "#eb6834"),
]
LO, HI = 3250, 4250
INK = "#1f2328"


def md_peaks(f, p, rel=0.03):
    m = (f > LO) & (f < HI)
    f, p = f[m], p[m]
    k = np.where((p[1:-1] > p[:-2]) & (p[1:-1] > p[2:]))[0] + 1
    top = p.max()
    return [(float(f[i]), float(p[i] / top)) for i in k if p[i] >= rel * top]


def main():
    atoms, H, D, _, _ = hessian(str(GEOM), "b3lyp", "aug-cc-pvdz")
    pol = np.array([1.0, 0.0, 0.0])
    f0, ph0, ir0 = polaritons(atoms, H, D, 0.0, OMEGA, pol)
    ref = max(i for f, p, i in zip(f0, ph0, ir0) if f > 50 and p < 0.5)

    fig, ax = plt.subplots(figsize=(8.5, 5.6))
    rows = []
    for k, (run, lam, label, c) in enumerate(SERIES):
        rdir = RUNS / run
        mu, dt = load(rdir)
        f, p = spectrum(mu, dt)
        m = (f > LO) & (f < HI)
        off = (len(SERIES) - 1 - k) * 1.25
        ax.plot(f[m], p[m] / p[m].max() + off, color=c, lw=1.6)
        ax.text(LO + 10, off + 0.95, label, color=c, fontsize=9, va="top")

        fr, ph, ir = polaritons(atoms, H, D, lam, OMEGA, pol)
        # at lam = 0 the photon is uncoupled: drop it; otherwise keep every mode in range
        modes = [(float(a), float(b), float(i)) for a, b, i in zip(fr, ph, ir)
                 if LO < a < HI and not (lam == 0 and b > 0.5)]
        for a, b, i in modes:
            if i / ref > 0.02:          # sticks only for modes that absorb along x
                ax.vlines(float(verlet(a, dt)), off, off + min(i / ref, 1.0) * 0.9,
                          color=INK, lw=1.0, ls=":")
        # MD uses all three dipole components, so match each MD peak to the nearest mode
        # of any x-strength (free O-H stretches show up through y and z)
        for fm, h in md_peaks(f, p):
            a, b, i = min(modes, key=lambda t: abs(float(verlet(t[0], dt)) - fm))
            v = float(verlet(a, dt))
            rows.append(dict(run=run, lam=lam, md_peak=round(fm), md_height=round(h, 3),
                             model_harmonic=round(a), model_md_dt05=round(v),
                             md_minus_model=round(fm - v),
                             photon_fraction=round(b, 2), model_ir_x_rel=round(i / ref, 2)))

    ax.axvline(float(verlet(OMEGA, 0.5)), color="0.6", lw=0.8, ls="--")
    ax.text(float(verlet(OMEGA, 0.5)) + 6, 3.55, "bare bonded O–H\n(MD 3693)", fontsize=8, color="0.4", va="top")
    ax.axvspan(3380, 3420, color="#eda100", alpha=0.15, lw=0)
    ax.text(3400, -0.12, "≈ 3400", ha="center", fontsize=8, color="#a06c00")
    ax.set_xlim(LO, HI)
    ax.set_ylim(-0.2, 3.75)
    ax.set_yticks([])
    ax.set_xlabel("frequency (cm$^{-1}$)")
    ax.set_title("H-bonded water dimer, B3LYP/aug-cc-pVDZ, 2 ps MD: IR ω²|μ(ω)|² (solid)\n"
                 "dotted = exact linear model at the dt = 0.5 fs Verlet frequency (height = IR strength)",
                 fontsize=10, loc="left")
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "cavity_aug_NM.png", dpi=180)
    with open(OUT / "peaks_aug_NM.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)
    print(f"wrote {(OUT / 'cavity_aug_NM.png').relative_to(REPO)} and peaks_aug_NM.csv")


if __name__ == "__main__":
    main()
