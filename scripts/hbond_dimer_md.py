"""
Hydrogen-bond analysis of water-dimer MD runs (made with scripts/campaigns/h2o_N2_hbond_dimer.sh).

Atom order from make_hbond_dimer.py: starting donor = O0 H1 H2 (H1 is the bonded H),
starting acceptor = O3 H4 H5.

For each run it follows the two H-bonds that can form in this dimer:
    H1 -> O3  (the starting H-bond)
    H4 -> O0  (the reverse one: the acceptor turns into the donor)
An H-bond is counted as "on" when H...O < 2.5 A and the O-H...O angle > 140 deg
(a common geometric criterion). It also gives spectra of single coordinates (each
O-H bond length, each H-O-H angle, O...O), which show what each bond does without
depending on how strongly it absorbs.

Usage:
    python scripts/hbond_dimer_md.py runs/h2o_N2/2026-12-17_hbond_dimer/<run> [...]
Writes results/h2o_N2/<campaign>/md_<run>.png and md_<run>.csv (per-coordinate peaks)
and prints a summary.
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
C_CM_FS = 2.99792458e-5          # speed of light in cm/fs
HB_R, HB_ANGLE = 2.5, 140.0
# harmonic bonded O-H of the static B3LYP dimer, per basis (make_hbond_dimer.py /
# harmonic_cavity.py). MD at dt = 0.5 fs runs O-H stretches ~19 cm^-1 faster (Verlet).
HARMONIC_BONDED_OH = {"cc-pvdz": 3648, "aug-cc-pvdz": 3674}


def angle(P, i, j, k):
    a, b = P[:, i] - P[:, j], P[:, k] - P[:, j]
    c = (a * b).sum(1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def dist(P, i, j):
    return np.linalg.norm(P[:, i] - P[:, j], axis=1)


def spectrum(x, dt_fs, pad=8):
    x = (x - x.mean()) * np.hanning(len(x))
    n = pad * len(x)
    return np.fft.rfftfreq(n, dt_fs) / C_CM_FS, np.abs(np.fft.rfft(x, n)) ** 2


def peaks(f, a, band, rel=0.15, top=3):
    m = (f > band[0]) & (f < band[1])
    f, a = f[m], a[m]
    i = [j for j in range(1, len(a) - 1) if a[j] > a[j - 1] and a[j] > a[j + 1] and a[j] > rel * a.max()]
    return sorted(((round(float(f[j])), round(float(a[j] / a.max()), 2)) for j in i), key=lambda t: -t[1])[:top]


def analyse(run):
    traj = read(run / "md.traj", ":")
    P = np.array([a.positions for a in traj])
    import json
    cfg = json.load(open(run / "in.json"))
    basis = str(cfg.get("basis", "")).lower()
    dt = cfg["timestep"] * cfg["steps"] / (len(P) - 1)        # fs between saved frames
    t = np.arange(len(P)) * dt / 1000                            # ps
    hb = {"H1→O3 (start)": (dist(P, 1, 3), angle(P, 0, 1, 3)),
          "H4→O0 (reverse)": (dist(P, 4, 0), angle(P, 3, 4, 0))}
    on = {k: (r < HB_R) & (a > HB_ANGLE) for k, (r, a) in hb.items()}
    # which water donates: the H-bond with the shorter H...O
    donor = np.where(hb["H1→O3 (start)"][0] < hb["H4→O0 (reverse)"][0], 0, 1)
    switches = int(np.abs(np.diff(donor)).sum())
    first = t[np.argmax(donor == 1)] if (donor == 1).any() else None

    coords = {"bonded O-H (O0-H1)": (dist(P, 0, 1), (3000, 4200)),
              "free O-H (O0-H2)": (dist(P, 0, 2), (3000, 4200)),
              "acceptor O-H (O3-H4)": (dist(P, 3, 4), (3000, 4200)),
              "acceptor O-H (O3-H5)": (dist(P, 3, 5), (3000, 4200)),
              "donor bend (H1-O0-H2)": (angle(P, 1, 0, 2), (1400, 1900)),
              "acceptor bend (H4-O3-H5)": (angle(P, 4, 3, 5), (1400, 1900)),
              "O...O": (dist(P, 0, 3), (30, 1000))}
    rows = []
    for name, (x, band) in coords.items():
        f, a = spectrum(x, dt)
        rows.append(dict(coordinate=name, mean=round(float(x.mean()), 4),
                         peaks=" ".join(f"{p}({h})" for p, h in peaks(f, a, band))))

    summ = dict(run=run.name, ps=round(float(t[-1]), 2),
                OO_mean=round(float(dist(P, 0, 3).mean()), 3),
                OO_range=f"{dist(P, 0, 3).min():.2f}-{dist(P, 0, 3).max():.2f}",
                start_hbond_on=round(float(on["H1→O3 (start)"].mean()), 2),
                reverse_hbond_on=round(float(on["H4→O0 (reverse)"].mean()), 2),
                neither_on=round(float((~on["H1→O3 (start)"] & ~on["H4→O0 (reverse)"]).mean()), 2),
                donor_switches=switches,
                first_switch_ps=None if first is None else round(float(first), 3))

    out = REPO / "results" / "h2o_N2" / run.parent.name
    out.mkdir(parents=True, exist_ok=True)
    with open(out / f"md_{run.name}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["coordinate", "mean", "peaks"])
        w.writeheader()
        w.writerows(rows)

    fig, ax = plt.subplots(3, 1, figsize=(9, 7.5), sharex=False,
                           gridspec_kw=dict(height_ratios=[1.2, 1, 1.1]))
    for (k, (r, a)), c in zip(hb.items(), ("#2a78d6", "#eb6834")):
        ax[0].plot(t, r, color=c, lw=0.8, label=f"{k}: on {on[k].mean():.0%} of the time")
    ax[0].axhline(HB_R, color="0.5", ls=":", lw=1)
    ax[0].text(t[-1], HB_R + 0.03, f"H-bond cut-off {HB_R} Å (and angle > {HB_ANGLE:.0f}°)",
               ha="right", fontsize=8, color="0.4")
    ax[0].set_ylabel("H···O distance (Å)")
    ax[0].set_xlabel("time (ps)")
    ax[0].legend(fontsize=8, loc="upper right")
    ax[0].set_title(f"{run.name}: which water donates the H-bond "
                    f"({switches} switches, first at {summ['first_switch_ps']} ps)", fontsize=10, loc="left")
    for name, c in (("bonded O-H (O0-H1)", "#2a78d6"), ("free O-H (O0-H2)", "0.55"),
                    ("acceptor O-H (O3-H4)", "#eb6834")):
        f, a = spectrum(coords[name][0], dt)
        m = (f > 3300) & (f < 4200)
        ax[1].plot(f[m], a[m] / a[m].max(), color=c, lw=1.3, label=name)
    ref = HARMONIC_BONDED_OH.get(basis)
    if ref:
        ax[1].axvline(ref, color="#2a78d6", ls="--", lw=0.8)
        ax[1].text(ref - 5, 0.55, f"harmonic bonded O–H\n(static dimer, {basis}, {ref})",
                   ha="right", va="top", fontsize=8, color="#2a78d6")
    ax[1].set_xlabel("frequency (cm⁻¹)")
    ax[1].set_ylabel("bond-length spectrum")
    ax[1].set_yticks([])
    ax[1].legend(fontsize=8, loc="upper left")
    for name, c in (("donor bend (H1-O0-H2)", "#2a78d6"), ("acceptor bend (H4-O3-H5)", "#eb6834")):
        f, a = spectrum(coords[name][0], dt)
        m = (f > 1450) & (f < 1850)
        ax[2].plot(f[m], a[m] / a[m].max(), color=c, lw=1.3, label=name)
    ax[2].set_xlabel("frequency (cm⁻¹)")
    ax[2].set_ylabel("bend-angle spectrum")
    ax[2].set_yticks([])
    ax[2].legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(out / f"md_{run.name}.png", dpi=180)
    plt.close(fig)
    return summ, rows, out


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for r in sys.argv[1:]:
        summ, rows, out = analyse(Path(r).resolve())
        print(" ".join(f"{k}={v}" for k, v in summ.items()))
        for row in rows:
            print(f"   {row['coordinate']:26s} mean {row['mean']:<8}  {row['peaks']}")
        print(f"   wrote {(out / ('md_' + summ['run'] + '.png')).relative_to(REPO)}")


if __name__ == "__main__":
    main()
