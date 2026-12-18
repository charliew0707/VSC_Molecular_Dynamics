"""
IR spectrum from all three dipole components (x, y, z), for clusters.

`infrared -m ase` uses only the x dipole, which is fine for one molecule lined up
along x but not for a hydrogen-bonded cluster, whose modes have dipoles in every
direction. Here the spectrum is the classical IR absorption
    A(w) ~ w^2 ( |FFT mu_x|^2 + |FFT mu_y|^2 + |FFT mu_z|^2 )
(orientation average, up to a constant), mean removed, Hann window, zero-padded.
The w^2 matters for clusters: without it, slow large-amplitude intermolecular motion
(~100-200 cm^-1) swamps the bend and O-H stretch by a factor of hundreds.
It reads dipole.dat (cols 2-4), else dipole.dat.gz.

Prints the main peaks in each band (intermolecular < 1000, bend 1300-1900, O-H
stretch 3000-4300 cm^-1, wide enough for an upper polariton), heights relative to the strongest peak overall, and, with --plot, writes <run>/spectrum_xyz.png
(or all runs in one figure with --out FILE).

Usage:
    python scripts/spectrum_xyz.py runs/h2o_N2/<campaign>/<run> [...] [--plot] [--out FILE]
    python scripts/spectrum_xyz.py ... --skip 200    # drop the first 200 steps
"""

import argparse
import json
from pathlib import Path

import numpy as np

C_CM_FS = 2.99792458e-5        # speed of light in cm/fs
PAD = 8
BANDS = {"intermolecular": (50, 1000), "bend": (1300, 1900), "O-H stretch": (3000, 4300)}


def load(run, skip=0):
    f = run / "dipole.dat"
    d = np.loadtxt(f if f.exists() else run / "dipole.dat.gz")
    dt = json.loads((run / "in.json").read_text()).get("timestep", 0.5)
    return d[skip:, 2:5], dt


def spectrum(mu, dt_fs):
    x = (mu - mu.mean(axis=0)) * np.hanning(len(mu))[:, None]
    n = PAD * len(x)
    freq = np.fft.rfftfreq(n, d=dt_fs) / C_CM_FS
    power = freq ** 2 * (np.abs(np.fft.rfft(x, n=n, axis=0)) ** 2).sum(axis=1)
    return freq, power


def peaks(freq, power, band, n=4, rel=0.01):
    """Strongest local maxima in a band, as (cm^-1, height relative to the strongest
    peak of the whole spectrum above 50 cm^-1); peaks below `rel` of it are noise."""
    top = power[freq > 50].max()
    m = (freq > band[0]) & (freq < band[1])
    f, p = freq[m], power[m]
    if len(p) < 3:
        return []
    k = np.where((p[1:-1] > p[:-2]) & (p[1:-1] > p[2:]))[0] + 1
    k = k[np.argsort(p[k])[::-1]]
    return [(round(float(f[i])), round(float(p[i] / top), 3)) for i in k[:n] if p[i] >= rel * top]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--skip", type=int, default=0, help="steps to drop at the start")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--out", help="one figure with every run")
    a = ap.parse_args()
    res = []
    for r in map(Path, a.runs):
        mu, dt = load(r, a.skip)
        f, p = spectrum(mu, dt)
        print(f"{r.name}  ({len(mu) - 1} steps, resolution {1 / ((len(mu) - 1) * dt * C_CM_FS):.0f} cm^-1)")
        for name, band in BANDS.items():
            print(f"   {name:15s} {peaks(f, p, band)}")
        res.append((r, f, p))
    if a.plot or a.out:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        figs = [(a.out, res)] if a.out else [(r / "spectrum_xyz.png", [x]) for x in res for r in [x[0]]]
        for path, rows in figs:
            fig, axs = plt.subplots(1, 2, figsize=(10, 1.2 + 1.6 * len(rows)), sharey=True,
                                    gridspec_kw=dict(width_ratios=[1.3, 1]))
            for i, (r, f, p) in enumerate(rows):
                off = (len(rows) - 1 - i) * 1.2
                for ax, (lo, hi) in zip(axs, [(0, 2000), (3000, 4300)]):
                    m = (f > lo) & (f < hi)
                    ax.plot(f[m], p[m] / p[m].max() + off, lw=1.4)
                    ax.set_xlim(lo, hi)
                axs[0].text(20, off + 0.85, r.name, fontsize=8)
            axs[0].set_title("bend and intermolecular (each panel normalised)", fontsize=9)
            axs[1].set_title("O–H stretch", fontsize=9)
            for ax in axs:
                ax.set_xlabel("frequency (cm$^{-1}$)")
            axs[0].set_yticks([])
            fig.tight_layout()
            fig.savefig(path, dpi=180)
            plt.close(fig)
            print(f"wrote {path}")


if __name__ == "__main__":
    main()
