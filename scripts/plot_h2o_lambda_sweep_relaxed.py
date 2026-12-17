"""
Old vs new single-water lambda sweep: photon starting at q = 0 (2026-10-02, 800 steps)
against the relaxed photon start (2026-12-17, 4000 steps). Same water, same method
(PySCF LDA/cc-pVDZ, chi neglected), cavity at the bend (1584 cm^-1).

Reads results/h2o/<campaign>/peaks.csv of both sweeps (run plot_h2o_sweep.py on each
first) and writes results/h2o/2026-12-17_lambda_sweep_relaxed/compare_q0.png:
    left   Rabi splitting vs lambda, both sweeps, with each linear fit through 0
    right  how far LP and UP move from the bare bend (symmetric = linear regime)

Usage:
    python scripts/plot_h2o_lambda_sweep_relaxed.py
"""

import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plot_h2o_sweep as sw

RES = sw.REPO / "results" / "h2o"
OLD, NEW = RES / "2026-10-02_lambda_sweep", RES / "2026-12-17_lambda_sweep_relaxed"
GREY, GREEN = "#9a9893", "#1baf7a"


def read(folder):
    rows = [r for r in csv.DictReader(open(folder / "peaks.csv"))
            if not r["run"].endswith("_chi")]
    bare = float(next(r for r in rows if float(r["lambda"]) == 0)["LP_cm-1"])
    pts = [(float(r["lambda"]), float(r["LP_cm-1"]), float(r["UP_cm-1"]))
           for r in rows if float(r["lambda"]) > 0 and r["Rabi_cm-1"]]
    lam, lp, up = map(np.array, zip(*pts))
    return bare, lam, lp, up


def main():
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4))
    for folder, c, m, lab in [(OLD, GREY, "s", "q = 0 start, 800 steps (2026-10-02)"),
                              (NEW, GREEN, "^", "relaxed start, 4000 steps (2026-12-17)")]:
        bare, lam, lp, up = read(folder)
        rabi = up - lp
        k = lam @ rabi / (lam @ lam)
        rms = np.sqrt(np.mean((rabi - k * lam) ** 2))
        x = np.linspace(0, 0.32, 2)
        axs[0].plot(x, k * x, color=c, lw=1, ls="--")
        axs[0].plot(lam, rabi, m, color=c, ms=8, mec="white",
                    label=f"{lab}\nΩ ≈ {k:.0f}·λ, scatter {rms:.0f} cm⁻¹")
        axs[1].plot(lam, bare - lp, m, color=c, ms=8, mec="white", label=f"LP below bend, {lab.split(',')[0]}")
        axs[1].plot(lam, up - bare, m, color=c, ms=8, mfc="none", mew=1.5, label=f"UP above bend, {lab.split(',')[0]}")
    axs[0].set_xlabel("coupling strength λ (a.u.)")
    axs[0].set_ylabel("Rabi splitting Ω$_R$ = UP − LP (cm$^{-1}$)")
    axs[0].set_title("Splitting vs coupling", fontsize=10)
    axs[0].legend(fontsize=8, loc="upper left")
    axs[0].set_xlim(0, 0.32)
    axs[0].set_ylim(0, 420)
    axs[1].set_xlabel("coupling strength λ (a.u.)")
    axs[1].set_ylabel("shift from the bare bend (cm$^{-1}$)")
    axs[1].set_title("Lower vs upper polariton shift (equal = symmetric)", fontsize=10)
    axs[1].legend(fontsize=7.5, loc="upper left")
    axs[1].set_xlim(0, 0.32)
    fig.tight_layout()
    fig.savefig(NEW / "compare_q0.png", dpi=200)
    print(f"wrote {NEW / 'compare_q0.png'}")


if __name__ == "__main__":
    main()
