# CLAUDE.md

Charlie Wade's personal research repo for vibrational strong coupling (VSC): cavity
Born–Oppenheimer MD of molecules in an optical cavity. It holds **runs, data, plots and
reports**. The physics code is the Flick group's, cloned next to this one and only
*used* from here. Since 2026-11-10 the default is the public release `cboamd`; the
development repo `polaritonic_deep_md` (all earlier runs) stays available as `--code pdm`.
**The default is always `cboamd`; don't change `configs/codes.json` "default".** Every run
is labelled with its code in `run_info.json` (`code` block; older runs:
`polaritonic_deep_md` block), and `runs/CODES.md` (from `scripts/list_codes.py`, refreshed
by `run.py`) lists every run's code.

```
~/Flick Group Code/
├── cboamd/                   # public group code (github flickgroup/cboamd), READ-ONLY, default
├── polaritonic_deep_md/      # group development code, READ-ONLY, --code pdm
└── VSC_Molecular_Dynamics/   # this repo (GitHub charliew0707)
```

`README.md` only says what the repo is and how it's organised. It should NOT need
editing when runs are added, so don't put results or how-to steps in it. How-to lives in
`docs/GUIDE.md` (update it when the workflow changes); findings go in dated `reports/`
and `results/<mol>/<campaign>/peaks.csv`.

## Hard rules

- **Never delete or overwrite anything already made** (runs, results, reports, envs,
  clones), on the machine or in the repo. Add alongside instead; ask if removal seems needed.
- **Never edit, commit to, or run inside `../cboamd` or `../polaritonic_deep_md`.** The
  only allowed command there is `git pull --ff-only`. Both have local pre-commit/pre-push
  hooks that block commits on purpose; don't remove or bypass them. Read their code freely.
- **Stage explicit paths, never `git add -A` / `git add .`.** Charlie runs his own tests
  in this repo, and a blanket add once pushed a half-finished run of his. Check
  `git status` and ask about run folders you didn't create.
- **Ask before deleting run data** you didn't create in this session.
- Start scripts with the **`vsc` conda env** (`/opt/anaconda3/envs/vsc/bin/python`).
  `run.py` then calls `cboamd`/`infrared` from the chosen code's env (`configs/codes.json`):
  `cboamd_public` for `--code cboamd`, `vsc` for `--code pdm`. The two codes install the
  same package/command names, so never install one into the other's env. The envs
  `cboamd` and `cboamd_clean` are Charlie's older setups: don't use or change them.
  Don't install into or run from base Anaconda.
- **Background jobs started by Claude are killed after ~30 min.** Size every batch to
  finish in under ~25 min (see costs below). Longer runs: give Charlie the command to run
  in his own terminal.

## Running

```bash
python scripts/run.py <molecule> <driver> [--code cboamd|pdm] [--cavity] [--lam L ...] \
    [--omega CM] [--steps N] [--set key=value] [--campaign NAME] [--name TAG] [--dry-run]
```

- Builds `in.json` from `configs/defaults.json` + `configs/molecules/<mol>.json` +
  `configs/drivers/<driver>.json` + CLI options. Makes a fresh folder
  `runs/<mol>/[<campaign>/]<run>/`, writes `run_info.json` (command + `code` name/commit),
  runs `cboamd` then `infrared -m ase`, and writes `dipole.dat.gz` / `energy.dat.gz`.
  It refuses to overwrite an existing folder.
- A sweep is a **campaign**: `scripts/campaigns/<name>.sh` (re-creates the runs) +
  `scripts/plot_<name>.py` (writes figures and `peaks.csv` to `results/<mol>/<campaign>/`).
  Campaign folders are date-prefixed, e.g. `2026-10-02_lambda_sweep`.
- Multi-molecule: `scripts/make_cluster.py` builds `geometries/<mol>_N<N>_<arrangement>-<axis>_R<R>A.xyz`;
  presets `configs/molecules/<mol>_N<N>.json` send runs to `runs/<mol>_N<N>/`; put R in `--name`.
- `check_energy.py` flags very short runs (~20 steps) as CHECK because it normalizes by
  the kinetic + photon energy *range*, which is tiny before motion builds up; compare the
  absolute H range (meV) with a full-length run instead Relaxed-photon-start runs (little energy
  moving) get the same false CHECK even at 4000 steps.
- Run folder suffixes the plot scripts rely on: `_bare` (no cavity, λ = 0), `_chi`
  (polarizability on), `_nochi` (off).
- Parallel PySCF: one process per run with `OMP_NUM_THREADS=1`.

### Approximate costs (8-core laptop)

| System | Driver | Per step, alone | Notes |
|---|---|---|---|
| CO₂ | NEP | ~5 ms | 10,000 steps ≈ 1 min; the default for CO₂ |
| CO₂ | PySCF, χ off | ~1.1 s | 5 runs × 800 steps in parallel ≈ 23 min (the limit) |
| H₂O | PySCF, χ off | ~0.17 s | 7 runs × 800 steps in parallel ≈ 7 min |
| H₂O | PySCF, χ on | ~0.8 s | batches of ≤ 3 × 800 steps ≈ 15 min |
| 2 H₂O | PySCF, χ off | ~1.2 s | 800 steps ≈ 17 min alone (measured 2026-11-18, OMP=1) |
| 2 H₂O H-bonded | PySCF B3LYP, χ off | ~0.78 s | 4000 steps ≈ 52 min alone, 4 threads (2026-12-17) |
| 2 H₂O H-bonded | PySCF B3LYP/aug-cc-pVDZ | ~1.4 s | 4000 steps ≈ 1.6 h alone, 4 threads; 4 runs × 2 threads: overnight |
| 2 H₂O H-bonded, cavity | PySCF B3LYP/aug-cc-pVDZ | ~2.3× bare | 4 runs × 2 threads (2026-12-18): bare 4.3 s/step (4.8 h), cavity 9.7 s/step (10.8 h) |
| 2 H₂O | PySCF, χ on | ~5.1 s | 800 steps ≈ 70 min: Charlie runs these himself |

Frequency resolution = 33356 / (steps × dt[fs]) cm⁻¹: 800 steps → 83, 10,000 → 6.7.

## Git / data policy

`.gitignore` keeps only `in.json`, `settings.json`, `run_info.json`, `dipole.dat.gz` and
`energy.dat.gz` from each run (enough to regenerate every spectrum and plot). Full
`.dat`, `md.traj` and logs stay on disk only. Plot scripts read `dipole.dat` if present,
else `dipole.dat.gz`. Runs committed before 2026-10-02 still have older tracked files.

## Physics / code gotchas (learned the hard way)

- **`infrared -m ase` uses only dipole x** (`dipole.dat` col 2). Orient the mode's
  dipole and the cavity polarization along x. CO₂ lies along x; H₂O uses
  `geometries/h2o-single-x.xyz` (C₂ axis along x). The old `h2o-single.xyz` is
  z-oriented, so its spectra came from noise.
- `dipole.dat` has 8 columns (the header lists 5): 2–4 = dipole used by `infrared`,
  5–7 = a second dipole.
- **`md.log` Etot excludes the cavity.** Conserved H = Etot + ½p² + ½(1+λ²χ)·ea²
  (p, ea from `photon.dat` cols 3–4). Use `scripts/check_energy.py`; ~1% fluctuation and
  < 0.5% drift is good. dt = 0.5 fs is fine, but velocity Verlet runs fast modes slightly
  fast: ω_MD = (2/dt)·arcsin(ω·dt/2), +0.5% (+19 cm⁻¹) for an O–H stretch at 3674, only
  +1.6 for a bend. Compare MD O–H peaks with `harmonic_cavity.py --dt 0.5`.
- **χ (polarizability) on** screens the cavity to ω_c/√(1+λ²χ), red-detuning it. One
  polariton dominates and the other can be too weak to see in short runs. The group's
  "resonant" variant scales ω_c by √(1+λ²χ).
- **Dipole self-energy shifts the resonance:** CO₂ (NEP) bare stretch is 2438 but the
  effective one is 2464, so true resonance is ≈ 2500 cm⁻¹. CO₂ detuning matches the exact
  linear (Hopfield + self-energy) model to 2.6 cm⁻¹. H₂O sits 40–60 cm⁻¹ below it (open
  question).
- **Photon start matters for H₂O.** All runs before 2026-11-18 start at q = 0, which
  kicks the cavity with energy ∝ (λμ)² (4× for two waters) and drives the dipole 20–30×
  harder than the relaxed start `--set qa0=<λμ_x/ω>`; polaritons shift by 10–50 cm⁻¹, so
  H₂O q = 0 runs are not in the linear regime. 1 H₂O / 2 H₂O at λ = 0.2: Rabi 239 / 375
  (q = 0) vs 271 / 354 (relaxed); ratio 1.57 vs 1.31 (√2 = 1.41). See
  `scripts/campaigns/h2o_relaxed_photon.sh` for how q0 is computed.
  At 4000 steps (relaxed): 1 H₂O Rabi 250, 2 H₂O 354 (first 1 ps), ratio 1.42 ≈ √2.
  **Since 2026-12-17 `run.py` does the relaxed start itself** for pyscf cavity runs
  (PySCF single-point dipole, recorded in `run_info.json` `photon_start`); `--q0-zero`
  gives the old start (folder suffix `_q0zero`).
- **Two aligned head-to-tail waters attract** (dipole–dipole): from R = 8 Å they touch
  (2.3 Å) at ~1.35 ps and bounce apart, doubling the spectral peaks. Analyse only the
  part of the run before contact (check separation with `scripts/molecule_motion.py`).
  Side by side (`--arrangement sidebyside`, shifted along y) they repel instead
  (8 → 11.6 Å in 2 ps) and librate ±22°: the usable arrangement for full runs.
  2 ps, λ = 0.2, relaxed: Rabi 340 (ratio 1.37 to one water, 248).
- **Hydrogen-bonded water: don't use LDA, and don't use cc-pVDZ** (2026-12-17,
  `scripts/make_hbond_dimer.py`, `results/h2o_N2/2026-12-17_hbond_dimer/`). LDA/cc-pVDZ
  binds the dimer 13.7 kcal/mol (ref 5.0), O···O 2.55 Å (ref 2.91), bent shape.
  B3LYP/cc-pVDZ looks fine at the minimum (2.88 Å, shift −105) but BSSE makes a
  doubly H-bonded cyclic dimer 0.32 kcal/mol *lower* than trans-linear, so in MD the
  H-bond rocks between the waters even at 10 K (first swap 0.2–0.3 ps): those runs
  (`*_b3lyp_ccpvdz_*`) are kept but superseded. **Chosen method: B3LYP/aug-cc-pVDZ**
  (`--set xc=b3lyp --set basis=aug-cc-pvdz`): O···O 2.911 Å, De 4.71 kcal/mol, bonded
  O–H shift −122 (ref ≈ −90), cyclic form 0.70 kcal/mol above (lit. ≈ 0.7).
  Single-water bend work stays on LDA; compare like with like and put the method in
  `--name`. Analyse dimer MD with `scripts/hbond_dimer_md.py` (H-bond on/off,
  per-bond spectra) and `scripts/spectrum_xyz.py`.
- **Predict before running: `scripts/harmonic_cavity.py`** = exact linear model of the
  same e-mode Hamiltonian (χ off): Hessian + one photon, coupling −ωλ∂μ/∂x, self-energy
  λ²∂μ∂μᵀ; Hessian cached in `results/<mol>/harmonic/`. Matches the relaxed single-water
  MD sweep within 3 cm⁻¹ at every λ. Dimer (B3LYP/aug, x = O···O axis): along x the
  bonded O–H (3674) dominates the IR, the 155/183 cm⁻¹ H-bond modes are strong, the bends
  are weak (~5%). Cavity at 3674: λ 0.05 → 3599/3746, 0.1 → 3526 + 3804/3913 (UP shared
  with free O–H), 0.2 → LP **3391** / UP 4071. So a "3400" peak in a dimer cavity run is
  the lower polariton, not an H-bond network band (liquid's 3400 needs ≳ 4 waters).
  **MD confirms it (2026-12-18, `aug` mode, `results/h2o_N2/2026-12-17_hbond_dimer/
  cavity_aug_NM.png`, `peaks_aug_NM.csv`):** H-bond held 100% of 2 ps in all four runs
  (10 K, 50 K, cavity λ 0.1/0.2; no swaps), bonded O–H 3693 at 10 K, 3704 at 50 K;
  λ 0.1 → 3545 / 3816 / 3933, λ 0.2 → **LP 3410** / UP 4096. Every MD peak is within
  9 cm⁻¹ of the Verlet-corrected linear model (most ≤ 6). With χ off the cavity leaves
  O···O (2.914 Å), bends and H-bond modes unchanged.
- **Thermal starts for spectra: `scripts/normal_mode_start.py`** (kT in every normal mode)
  rather than `add_velocities.py` (random Maxwell–Boltzmann draw leaves some modes
  almost unexcited in a 6-atom cluster, so peak heights are random).
- **Molecules rotate** when the polarization is tilted from their dipole (H₂O strongly,
  CO₂ beyond ~45°), so tilted-cavity runs are not clean cos θ tests. H₂O swings back
  and forth (libration); quote the largest swing from `scripts/molecule_motion.py`. The
  2026-10-02 report's "49° at θ = 30°" was the final-frame angle; the largest swing is 72°.
- Short runs: unwindowed FFT side lobes are ~20% of the main peak. H₂O peak finding uses
  zero-padding plus a ≥ 50% height rule (`plot_h2o_sweep.py`). CO₂ uses the group
  benchmark's method (`plot_co2_sweep.py`).
- CO₂ NEP models = `<code repo>/tests/e2e/no-polar/mlip/models/` (identical in both codes;
  `co2.json` writes `{code}/...`). The public `cboamd` has no `ff` driver (use `--code pdm`). NEP runs
  print a harmless ASE `FutureWarning`.

## Validation anchors

- CO₂ NEP λ sweep reproduces the group's `tests/e2e/compare_with_bonini2024` branches
  exactly (e.g. λ = 0.1, χ on: LP 2105 / UP 2525, Ω_R = 420 cm⁻¹).
- H₂O PySCF (LDA/cc-pVDZ, χ off), **relaxed photon start, 4000 steps** (2026-12-17,
  `results/h2o/2026-12-17_lambda_sweep_relaxed/`): Ω_R = 1239·λ cm⁻¹ (63/123/185/248/311/371
  at λ = 0.05…0.3, each within 1.3 cm⁻¹ of the line), UP shifts slightly more than LP,
  no overtones. The old q = 0, 800-step sweep gave ≈ 1265·λ (scatter 7 cm⁻¹, LP-heavy,
  overtones up to 11% of the bend from the kick).

## Plots and reports

- Matplotlib style: fixed categorical colours per series (NEP χ on `#2a78d6` ●,
  NEP χ off `#eb6834` ■, PySCF χ off `#1baf7a` ▲, PySCF χ on `#eda100` ●), shared
  `INK`/`SURFACE` constants in `plot_co2_sweep.py`. Look at each PNG before committing.
- Reports: LaTeX in `reports/`, built with `tectonic <file>.tex` (installed in `vsc`).
  Figures come from `../results/` via `\graphicspath`. Commit `.tex` + `.pdf`.
- Commit messages end with the `Co-Authored-By` line the harness provides.
