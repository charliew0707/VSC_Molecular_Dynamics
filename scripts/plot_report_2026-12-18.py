"""
Two summary figures for reports/2026-12-18_weekly_report.tex:

1. results/h2o_N2/2026-12-17_hbond_dimer/model_vs_md.png
   Every polariton / O-H peak from MD minus the exact linear model
   (scripts/harmonic_cavity.py), plain harmonic (open) and at the dt = 0.5 fs
   velocity-Verlet frequency (filled). Single water: relaxed lambda sweep
   (results/h2o/2026-12-17_lambda_sweep_relaxed/peaks.csv, LDA/cc-pVDZ, relaxed
   LDA geometry for the model). Dimer: peaks_aug_NM.csv (B3LYP/aug-cc-pVDZ).

2. results/h2o_N2/2026-12-17_hbond_dimer/hbond_ccpvdz_vs_aug.png
   H...O distances of both possible H-bonds against time, 10 K bare dimer,
   B3LYP/cc-pVDZ (rocks) vs B3LYP/aug-cc-pVDZ (holds). Needs md.traj (on disk only).

Usage:
    python scripts/plot_report_2026-12-18.py
"""

import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ase.io import read

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from harmonic_cavity import hessian, polaritons, verlet          # noqa: E402

OUT = REPO / "results" / "h2o_N2" / "2026-12-17_hbond_dimer"
INK, GRID = "#1f2328", "#e3e3e3"
GREEN, BLUE, ORANGE = "#1baf7a", "#2a78d6", "#eb6834"


def single_water_rows():
    atoms, H, D, _, _ = hessian(str(REPO / "geometries" / "h2o-single-x_lda_relaxed.xyz"),
                                "lda,vwn", "cc-pvdz")
    pol = np.array([1.0, 0.0, 0.0])
    rows = []
    path = REPO / "results" / "h2o" / "2026-12-17_lambda_sweep_relaxed" / "peaks.csv"
    for r in csv.DictReader(open(path)):
        lam = float(r["lambda"])
        if lam == 0:
            continue
        f, ph, _ = polaritons(atoms, H, D, lam, 1584.0, pol)
        pol_modes = sorted(float(x) for x, p in zip(f, ph) if p > 0.2)   # LP, UP
        for md, model in zip((float(r["LP_cm-1"]), float(r["UP_cm-1"])), pol_modes):
            rows.append((md, model, float(verlet(model, 0.5))))
    return rows


def dimer_rows():
    rows = []
    for r in csv.DictReader(open(OUT / "peaks_aug_NM.csv")):
        rows.append((float(r["md_peak"]), float(r["model_harmonic"]), float(r["model_md_dt05"])))
    return rows


def fig_model_vs_md():
    sw, dm = single_water_rows(), dimer_rows()
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for rows, c, lab in ((sw, GREEN, "one water, bend polaritons (LDA/cc-pVDZ, λ 0.05–0.3)"),
                         (dm, BLUE, "H-bonded dimer, O–H region (B3LYP/aug-cc-pVDZ, λ 0, 0.1, 0.2)")):
        md = np.array([r[0] for r in rows])
        ax.scatter(md, md - np.array([r[1] for r in rows]), s=42, facecolors="none",
                   edgecolors=c, lw=1.3)
        ax.scatter(md, md - np.array([r[2] for r in rows]), s=42, color=c, label=lab)
    ax.axhline(0, color=INK, lw=0.8)
    ax.axhspan(-8.5, 8.5, color=GRID, alpha=0.6, lw=0, zorder=0)
    ax.text(1350, 10, "± half the 17 cm⁻¹ resolution", fontsize=8, color="0.4")
    ax.set_xlabel("MD peak (cm$^{-1}$)")
    ax.set_ylabel("MD − linear model (cm$^{-1}$)")
    ax.set_title("open: plain harmonic model    filled: model at the dt = 0.5 fs Verlet frequency",
                 fontsize=9, loc="left")
    ax.legend(fontsize=8, loc="upper left", frameon=False)
    ax.set_ylim(-15, 32)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "model_vs_md.png", dpi=180)
    plt.close(fig)
    allr = sw + dm
    print("max |MD - Verlet model| =", max(abs(a - c) for a, _, c in allr),
          " max |MD - harmonic| =", max(abs(a - b) for a, b, _ in allr))


def hb_distances(run):
    traj = read(REPO / "runs" / "h2o_N2" / "2026-12-17_hbond_dimer" / run / "md.traj", ":")
    P = np.array([a.positions for a in traj])
    d13 = np.linalg.norm(P[:, 1] - P[:, 3], axis=1)
    d40 = np.linalg.norm(P[:, 4] - P[:, 0], axis=1)
    t = np.linspace(0, 2.0, len(P))
    return t, d13, d40


def fig_hbond():
    fig, axs = plt.subplots(2, 1, figsize=(8, 4.8), sharex=True)
    for ax, (run, title) in zip(axs, (
            ("pyscf_hbond_b3lyp_ccpvdz_T10K_bare", "B3LYP/cc-pVDZ, 10 K: the H-bond swaps between the waters"),
            ("pyscf_hbond_b3lyp_aug_NM10K_bare", "B3LYP/aug-cc-pVDZ, 10 K: the H-bond holds"))):
        t, a, b = hb_distances(run)
        ax.plot(t, a, color=BLUE, lw=1, label="H1···O3 (water A donates, the starting bond)")
        ax.plot(t, b, color=ORANGE, lw=1, label="H4···O0 (water B donates, reversed bond)")
        ax.axhline(2.5, color="0.5", ls=":", lw=1)
        ax.set_ylabel("H···O (Å)")
        ax.set_title(title, fontsize=9, loc="left")
        ax.set_ylim(1.6, 3.9)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axs[0].legend(fontsize=7.5, loc="upper right", frameon=False, ncol=1)
    axs[1].text(2.0, 2.53, "H-bond cut-off 2.5 Å", ha="right", fontsize=7.5, color="0.4")
    axs[1].set_xlabel("time (ps)")
    fig.tight_layout()
    fig.savefig(OUT / "hbond_ccpvdz_vs_aug.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    fig_model_vs_md()
    fig_hbond()
    print("wrote model_vs_md.png and hbond_ccpvdz_vs_aug.png in", OUT.relative_to(REPO))
