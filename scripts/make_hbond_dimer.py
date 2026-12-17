"""
Build the hydrogen-bonded water dimer and compare electronic-structure methods on it.

The dimer: one water (the *donor*) points one O-H straight at the other water's oxygen
(the *acceptor*), whose two H atoms point away, tilted out of the donor plane. This is
the standard "trans-linear" dimer, the smallest piece of the hydrogen-bond network.

For each method (xc functional, basis) it does, with PySCF and nothing installed extra:
  1. scan   rigid O...O distance scan from 2.5 to 4.0 A: binding curve
            E(dimer) - 2 E(monomer), monomers at the dimer's (rigid) geometry;
  2. relax  full geometry optimisation of the dimer and of one water (ASE BFGS
            driving PySCF gradients) -> O...O distance, binding energy De;
  3. harmonic frequencies and IR intensities (finite differences of the PySCF
            gradient and dipole) of the relaxed dimer and water -> the bonded O-H
            stretch shift, the quantity we will look for in the MD spectra.

Writes (never overwrites):
  geometries/h2o_N2_hbond_<method>.xyz            relaxed dimer, donor = atoms 0-2
  results/h2o_N2/2026-12-17_hbond_dimer/<method>/  scan.csv, relax.json, modes.csv
then `--summary` collects every method into summary.csv and two figures.

IR intensities in modes.csv are in arbitrary units: compare within a method only.
The LDA geometry file written on 2026-12-17 before a fix also carries stale `forces`
from the last finite-difference step; its positions are correct.

Reference values (CCSD(T)-quality, for the electronic minimum): R(O...O) about
2.91 A, De about 5.0 kcal/mol. Measured O-H stretches: free water 3657 (symmetric) and
3756 (antisymmetric); dimer donor (bonded) O-H about 3600.

Usage (vsc env; single points, no MD):
    OMP_NUM_THREADS=1 python scripts/make_hbond_dimer.py lda,vwn ccpvdz
    python scripts/make_hbond_dimer.py pbe ccpvdz
    python scripts/make_hbond_dimer.py --summary
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from ase import Atoms, io as aio, units
from ase.calculators.calculator import Calculator, all_changes
from ase.optimize import BFGS

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "results" / "h2o_N2" / "2026-12-17_hbond_dimer"
HARTREE_KCAL = 627.5095
REF = dict(R_OO=2.91, De_kcal=5.0)


def tag(xc, basis):
    return f"{xc.split(',')[0].replace('-', '')}_{basis}".lower()


class PySCFCalc(Calculator):
    """Minimal ASE calculator: RKS energy, forces and dipole from PySCF."""
    implemented_properties = ["energy", "forces", "dipole"]

    def __init__(self, xc, basis, **kw):
        super().__init__(**kw)
        self.xc, self.basis = xc, basis
        self.dm = None

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        from pyscf import dft, gto
        mol = gto.M(atom=[(s, p) for s, p in zip(atoms.get_chemical_symbols(), atoms.positions)],
                    basis=self.basis, unit="Angstrom", verbose=0)
        mf = dft.RKS(mol)
        mf.xc = self.xc
        mf.conv_tol = 1e-10
        e = mf.kernel(dm0=self.dm if self.dm is not None and self.dm.shape[-1] == mol.nao else None)
        if not mf.converged:
            raise RuntimeError("SCF not converged")
        self.dm = mf.make_rdm1()
        g = mf.nuc_grad_method().kernel()
        self.results = dict(energy=e * units.Hartree,
                            forces=-g * units.Hartree / units.Bohr,
                            dipole=np.array(mf.dip_moment(unit="AU", verbose=0)) * units.Bohr)


def monomer():
    """The water used in every run so far (geometries/h2o-single-x.xyz)."""
    w = aio.read(REPO / "geometries" / "h2o-single-x.xyz")
    p = w.positions - w.positions[0]
    return w.get_chemical_symbols(), np.linalg.norm(p[1]), \
        np.arccos(p[1] @ p[2] / np.linalg.norm(p[1]) / np.linalg.norm(p[2]))


def dimer(R, r_oh, hoh, tilt=np.radians(57.0)):
    """Trans-linear dimer, donor O at the origin, bonded H along +x, acceptor O at (R,0,0).
    Donor in the x-y plane; acceptor bisector in the x-y plane at `tilt` from +x, its H
    atoms above and below that plane (Cs symmetry)."""
    d = [[0, 0, 0], [r_oh, 0, 0], [r_oh * np.cos(hoh), r_oh * np.sin(hoh), 0]]
    u = np.array([np.cos(tilt), -np.sin(tilt), 0.0])
    z = np.array([0, 0, 1.0])
    oa = np.array([R, 0, 0])
    a = [oa, oa + r_oh * (np.cos(hoh / 2) * u + np.sin(hoh / 2) * z),
         oa + r_oh * (np.cos(hoh / 2) * u - np.sin(hoh / 2) * z)]
    return Atoms("OHHOHH", positions=np.array(d + [list(x) for x in a]))


def harmonic(atoms, calc, name, workdir):
    from ase.vibrations import Infrared
    atoms = atoms.copy()
    atoms.calc = calc
    ir = Infrared(atoms, name=str(workdir / f"ir_{name}"), delta=0.01, nfree=2)
    ir.run()
    freqs = np.real(ir.get_frequencies())              # cm^-1
    ints = ir.intensities / (units.Debye / units.Angstrom) ** 2 / units._amu
    modes = [ir.get_mode(i) for i in range(len(freqs))]
    ir.clean()
    return freqs, ints, modes


def oh_character(atoms, mode):
    """Which O-H bonds a mode stretches: returns per-bond stretch amplitude."""
    p = atoms.positions
    out = []
    for o, h in [(0, 1), (0, 2), (3, 4), (3, 5)][: len(p) // 3 * 2]:
        b = (p[h] - p[o]) / np.linalg.norm(p[h] - p[o])
        out.append(abs((mode[h] - mode[o]) @ b))
    return out


def run_method(xc, basis):
    t = tag(xc, basis)
    work = OUT / t
    if work.exists():
        sys.exit(f"{work} exists; not overwriting.")
    work.mkdir(parents=True)
    geom = REPO / "geometries" / f"h2o_N2_hbond_{t}.xyz"
    if geom.exists():
        sys.exit(f"{geom} exists; not overwriting.")
    symbols, r_oh, hoh = monomer()
    calc = PySCFCalc(xc, basis)

    # 1. rigid scan
    w = Atoms(symbols, positions=[[0, 0, 0], [r_oh, 0, 0], [r_oh * np.cos(hoh), r_oh * np.sin(hoh), 0]])
    w.calc = calc
    e_mono = w.get_potential_energy()
    rows = []
    for R in np.arange(2.5, 4.01, 0.1):
        d = dimer(R, r_oh, hoh)
        d.calc = calc
        be = (d.get_potential_energy() - 2 * e_mono) / units.Hartree * HARTREE_KCAL
        rows.append(dict(R_OO=round(R, 2), binding_kcal=round(be, 3)))
        print(f"  scan R = {R:.2f} A  E_bind = {be:7.3f} kcal/mol", flush=True)
    with open(work / "scan.csv", "w", newline="") as f:
        cw = csv.DictWriter(f, fieldnames=list(rows[0]))
        cw.writeheader()
        cw.writerows(rows)
    r0 = min(rows, key=lambda r: r["binding_kcal"])["R_OO"]

    # 2. relax monomer and dimer (start from the scan minimum)
    w = w.copy()
    w.calc = calc
    BFGS(w, logfile=str(work / "bfgs_monomer.log")).run(fmax=0.005, steps=200)
    e_w = w.get_potential_energy()
    d = dimer(r0, r_oh, hoh)
    d.calc = calc
    BFGS(d, logfile=str(work / "bfgs_dimer.log")).run(fmax=0.005, steps=400)
    e_d = d.get_potential_energy()
    p = d.positions
    R_OO = float(np.linalg.norm(p[3] - p[0]))
    ang = float(np.degrees(np.arccos((p[0] - p[1]) @ (p[3] - p[1]) /
                                     np.linalg.norm(p[0] - p[1]) / np.linalg.norm(p[3] - p[1]))))
    De = float((2 * e_w - e_d) / units.Hartree * HARTREE_KCAL)
    mu = d.get_dipole_moment() / units.Bohr                 # a.u.

    # 3. harmonic frequencies / IR
    fw, iw, _ = harmonic(w, calc, "monomer", work)
    fd, idd, md = harmonic(d, calc, "dimer", work)
    modes = []
    for k, (f_, i_) in enumerate(zip(fd, idd)):
        ch = oh_character(d, md[k]) if f_ > 3000 else []
        kind = ""
        if ch:
            j = int(np.argmax(ch))
            kind = ["donor bonded O-H", "donor free O-H", "acceptor O-H", "acceptor O-H"][j]
        modes.append(dict(system="dimer", freq_cm=round(f_, 1), ir_intensity=round(float(i_), 4), kind=kind))
    for f_, i_ in zip(fw, iw):
        modes.append(dict(system="monomer", freq_cm=round(f_, 1), ir_intensity=round(float(i_), 4), kind=""))
    with open(work / "modes.csv", "w", newline="") as f:
        cw = csv.DictWriter(f, fieldnames=list(modes[0]))
        cw.writeheader()
        cw.writerows(modes)

    mono_oh = sorted(f_ for f_ in fw if f_ > 3000)
    bonded = [m["freq_cm"] for m in modes if m["kind"] == "donor bonded O-H"]
    info = dict(xc=xc, basis=basis, R_OO_A=round(R_OO, 3), OH_O_angle_deg=round(ang, 1),
                De_kcal=round(De, 3), scan_min_R=r0, dipole_au=[round(x, 4) for x in mu],
                monomer_OH_sym=round(mono_oh[0], 1), monomer_OH_asym=round(mono_oh[-1], 1),
                bonded_OH=bonded[0] if bonded else None,
                bonded_shift=round(bonded[0] - mono_oh[0], 1) if bonded else None,
                monomer_bend=round(sorted(f_ for f_ in fw if 1000 < f_ < 2000)[0], 1),
                structure="trans-linear" if ang > 160 else "NOT trans-linear (bent/cyclic)")
    (work / "relax.json").write_text(json.dumps(info, indent=2))

    # fresh Atoms: no calculator results (the last stored forces would be from a
    # finite-difference displacement, not this geometry)
    d = Atoms(d.get_chemical_symbols(), positions=d.positions, cell=[20.0, 20.0, 20.0], pbc=False)
    d.center()
    d.info.update(structure=info["structure"], OH_O_angle_deg=info["OH_O_angle_deg"], molecules=2, molecule="h2o", arrangement="hbond", donor="atoms 0-2",
                  acceptor="atoms 3-5", xc=xc, basis=basis, R_OO_A=round(R_OO, 3),
                  De_kcal=round(De, 3), made_by="scripts/make_hbond_dimer.py")
    aio.write(geom, d, format="extxyz")
    print(json.dumps(info, indent=2))
    print(f"wrote {geom.relative_to(REPO)} and {work.relative_to(REPO)}/")


def summary():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, str(REPO / "scripts"))
    import plot_h2o_sweep as sw   # noqa: F401  (house style)
    colours = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8f5bd6"]
    infos = [json.loads(p.read_text()) for p in sorted(OUT.glob("*/relax.json"))]
    for i in infos:   # runs made before the "structure" field existed
        i.setdefault("structure", "trans-linear" if i["OH_O_angle_deg"] > 160 else "NOT trans-linear (bent/cyclic)")
    with open(OUT / "summary.csv", "w", newline="") as f:
        cw = csv.DictWriter(f, fieldnames=[k for k in infos[0] if k != "dipole_au"])
        cw.writeheader()
        for i in infos:
            cw.writerow({k: v for k, v in i.items() if k != "dipole_au"})
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for row, (c, i) in enumerate(zip(colours, infos)):
        t = tag(i["xc"], i["basis"])
        lab = f"{i['xc'].split(',')[0].upper()} / {i['basis']}"
        s = list(csv.DictReader(open(OUT / t / "scan.csv")))
        axs[0].plot([float(r["R_OO"]) for r in s], [float(r["binding_kcal"]) for r in s],
                    "o-", ms=3, color=c, label=lab)
        m = [r for r in csv.DictReader(open(OUT / t / "modes.csv")) if r["system"] == "dimer"]
        f_ = np.array([float(r["freq_cm"]) for r in m]) - i["monomer_OH_sym"]
        a_ = np.array([float(r["ir_intensity"]) for r in m])
        keep = f_ > -400
        y0 = len(infos) - 1 - row
        axs[1].vlines(f_[keep], y0, y0 + 0.8 * a_[keep] / a_[keep].max(), color=c, lw=2.5)
        axs[1].text(-395, y0 + 0.55, lab + ("  (bent!)" if "NOT" in i["structure"] else ""),
                    fontsize=8, color=c)
    axs[0].axvline(REF["R_OO"], color="k", ls="--", lw=1)
    axs[0].axhline(-REF["De_kcal"], color="k", ls="--", lw=1)
    axs[0].text(REF["R_OO"] + 0.03, -REF["De_kcal"] + 0.3, "reference minimum", fontsize=8)
    axs[0].set_xlabel("O···O distance (Å), rigid monomers")
    axs[0].set_ylabel("binding energy (kcal/mol)")
    axs[0].set_title("Binding curve of the water dimer", fontsize=10)
    axs[0].legend(fontsize=8, loc="lower right")
    axs[1].axvline(0, color="k", lw=1)
    axs[1].axvspan(-100, -85, color="k", alpha=0.12, lw=0)
    axs[1].text(-92, 0.25, "accurate\nharmonic\nshift", fontsize=7, ha="center", va="bottom")
    axs[1].set_xlim(-400, 230)
    axs[1].set_yticks([])
    axs[1].set_xlabel("dimer O–H stretch minus free-water symmetric stretch (cm$^{-1}$)")
    axs[1].set_title("O–H stretches of the dimer (harmonic, each method vs its own water)", fontsize=10)
    axs[1].grid(axis="y", visible=False)
    fig.tight_layout()
    fig.savefig(OUT / "methods.png", dpi=200)
    print((OUT / "summary.csv").read_text())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xc", nargs="?")
    ap.add_argument("basis", nargs="?", default="ccpvdz")
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    summary() if a.summary else run_method(a.xc, a.basis)
