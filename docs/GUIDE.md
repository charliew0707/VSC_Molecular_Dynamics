# Running VSC simulations: a guide

How to run cavity MD with the Flick group's code from this repo: where everything
lives, where results are saved, and what to watch out for.

Since 2026-11-10 the default code is the public release
[`cboamd`](https://github.com/flickgroup/cboamd) (the code from Li, Car & Flick,
arXiv:2609.22022), and it stays the default for all new runs. The group development
repo `polaritonic_deep_md`, used for every run before that date, is still installed
and can be chosen with `--code pdm` (e.g. to reproduce an old run, or for `ff`).

**Which code made which run:** every run's `run_info.json` has a `code` block (name,
repo, commit). `runs/CODES.md` lists every run with its code; `run.py` refreshes it
after each run, or run `python scripts/list_codes.py`.

---

## 1. The big picture

```
~/Flick Group Code/
├── cboamd/                       ← PUBLIC group code (default). Read-only: only `git pull`.
├── polaritonic_deep_md/          ← group development code (--code pdm). Read-only too.
└── VSC_Molecular_Dynamics/       ← YOUR repo: inputs, runs, data, plots, reports.
    ├── configs/                  ← presets that run.py combines into in.json
    │   ├── codes.json            ←   which code/env each --code uses, and the default
    │   ├── defaults.json         ←   steps, timestep, nphoton
    │   ├── molecules/co2.json    ←   geometry, cavity frequency (cm⁻¹), polarization
    │   ├── molecules/h2o.json
    │   └── drivers/{pyscf,nep,ff}.json  ← backend settings (xc, basis, polar...)
    ├── geometries/               ← .xyz starting structures
    ├── runs/<molecule>/<run>/    ← ★ every run's inputs + raw output data land here
    ├── scripts/run.py            ← the launcher
    ├── scripts/*.py              ← analysis / plotting
    ├── results/<molecule>/       ← finished figures you want to keep
    ├── reports/                  ← write-ups (.tex, .pdf)
    ├── large/                    ← big files git ignores (NEP models, huge trajectories)
    └── environment.yml           ← the `vsc` conda environment
```

**Rule of thumb:** the group code does the physics. Everything you create goes
in `VSC_Molecular_Dynamics`.

---

## 2. One-time setup (already done on this laptop)

Each code has its **own conda environment**, because both install a package and
commands called `cboamd` / `infrared`; installing both into one environment would
make one silently replace the other.

| `--code` | Code folder | Conda env | Notes |
|---|---|---|---|
| `cboamd` (default) | `../cboamd` | `cboamd_public` | public release; drivers `pyscf`, `nep`, `deepmd` |
| `pdm` | `../polaritonic_deep_md` | `vsc` | development repo; also has the `ff` driver |

How they were made:

```bash
cd ~/"Flick Group Code/VSC_Molecular_Dynamics"
conda env create -f environment.yml          # the vsc env
conda activate vsc
pip install -e ../polaritonic_deep_md

git clone https://github.com/flickgroup/cboamd.git ../cboamd
conda create -n cboamd_public --clone vsc    # same packages as vsc
/opt/anaconda3/envs/cboamd_public/bin/pip install --no-deps -e ../cboamd
```

`pip install -e` *links* the code into the environment instead of copying it, so a
`git pull` takes effect immediately with no reinstall. You always start `run.py`
from `vsc`; it calls `cboamd` and `infrared` from the chosen code's environment
itself (listed in `configs/codes.json`). The older envs `cboamd` and `cboamd_clean`
are earlier setups and aren't used by `run.py`.

Don't use the base Anaconda environment. Its scipy is broken and `cboamd`
crashes on import.

---

## 3. Doing a run

Start every new terminal with:

```bash
conda activate vsc
cd ~/"Flick Group Code/VSC_Molecular_Dynamics"
```

Then:

```bash
python scripts/run.py <molecule> <driver> [options]
```

### Common recipes

| Goal | Command |
|---|---|
| Bare molecule (no cavity), reference spectrum | `python scripts/run.py h2o pyscf` |
| Molecule in a cavity on resonance | `python scripts/run.py h2o pyscf --cavity --lam 0.1` |
| Coupling-strength sweep (one run per λ) | `python scripts/run.py h2o pyscf --cavity --lam 0.02 0.05 0.1 0.2` |
| Detuned cavity | `python scripts/run.py co2 ff --cavity --lam 0.1 --omega 2300` |
| Longer run, better spectral resolution | `python scripts/run.py h2o pyscf --cavity --lam 0.1 --steps 8000` |
| Different DFT basis/functional | `python scripts/run.py h2o pyscf --set basis=augccpvdz --set xc=pbe` |
| Label a run | `... --name first_try` |
| Use the old development code | `... --code pdm` |
| Check the input without running | `... --dry-run` |
| Skip the IR spectrum step | `... --no-ir` |

### All options

| Option | Meaning | Default |
|---|---|---|
| `molecule` | a file in `configs/molecules/` (`co2`, `h2o`) | required |
| `driver` | a file in `configs/drivers/` (`pyscf`, `nep`, `ff`) | required |
| `--code NAME` | which group code to run: `cboamd` or `pdm` (`configs/codes.json`) | `cboamd` |
| `--cavity` | turn photons on | off |
| `--lam L [L ...]` | coupling strength(s) λ in a.u.; several values → several runs | `0.05` |
| `--omega W` | cavity frequency in **cm⁻¹** | molecule preset (CO₂ 2430, H₂O 1584) |
| `--steps N` | MD steps | `2000` |
| `--dt T` | timestep in fs | `0.5` |
| `--set KEY=VALUE` | override any `in.json` key (repeatable) | none |
| `--name TAG` | append a tag to the folder name | none |
| `--campaign NAME` | put the run in `runs/<molecule>/NAME/` (for sweeps; drops the date from each run name) | none |
| `--dry-run` | print `in.json` and folder name only | off |
| `--q0-zero` | start the photon at q = 0 (the old behaviour; folder gets `_q0zero`) | off: relaxed start |
| `--no-ir` | don't run `infrared` afterwards | off |

`--set` accepts JSON values: `--set steps=500`, `--set polar=true`,
`--set 'lambda_vector=[[0,1,0]]'`.

### Drivers

| Driver | What it is | Speed | Works for |
|---|---|---|---|
| `ff` | built-in classical CO₂ force field | seconds | **CO₂ only**, and only with `--code pdm` |
| `pyscf` | DFT on the fly (LDA / cc-pVDZ by default) | minutes to hours | any molecule |
| `nep` | trained neural-network potential | fast (200 cavity steps ≈ 1 s) | only where a model exists: CO₂ (see §7) |

**Rough cost:** 10 PySCF H₂O steps take about 3 s on this laptop, so the default
2000 steps takes about 10 minutes. CO₂ `ff` runs 200 steps in well under a second.

---

## 4. Where the data goes

Each run creates **its own new folder**:

```
runs/<molecule>/<date>_<driver>[_cav_w<ω cm⁻¹>_lam<λ>][_<name>]/
```

For example:

```
runs/h2o/2026-09-29_pyscf/                         bare H₂O, PySCF
runs/h2o/2026-09-29_pyscf_cav_w1584_lam0.1/        H₂O in cavity, ω=1584 cm⁻¹, λ=0.1
runs/co2/2026-09-29_ff_cav_w2430_lam0.05_sweep1/   tagged with --name sweep1
```

The launcher **refuses to overwrite** an existing folder. To repeat an identical
run on the same day, give it a `--name`.

### What's in a run folder

| File | Contents | Units |
|---|---|---|
| `in.json` | exact input given to `cboamd` | |
| `run_info.json` | command used, start time, machine, Python, **which code and its commit** (`code`; runs before 2026-11-10 have `polaritonic_deep_md` instead) | |
| `run.log` | everything printed during the run (check here if it fails) | |
| `settings.json` | the full settings `cboamd` actually used, including defaults | |
| `md.log` | per-step time, total/potential/kinetic energy, temperature | ps, eV, K |
| `dipole.dat` | 8 columns (header lists only 5): 0 step, 1 time, **2–4 dipole x/y/z used by `infrared`** (`dipolepol` in the code), 5–7 a second dipole x/y/z (`dipole`; `compare_bend_hanning.py` uses col 7) | a.u. |
| `energy.dat` | step, time, energy | eV |
| `photon.dat` | step, time, then qa, pa, Ea for each cavity mode | a.u. |
| `polarizability.dat` | step, time, 3×3 polarizability tensor | a.u. |
| `force.dat` | step, time, force on every atom (x,y,z) | eV/Å |
| `force_bare.dat` | same but without the cavity field (cavity runs only) | eV/Å |
| `position.dat` | step, time, coordinates (+ velocities) | Å |
| `md.traj` | ASE trajectory: open with `ase gui md.traj` or `ase.io.read` | |
| `velocities.xyz` | final velocities | |
| `spectrum_ase.dat` | **IR spectrum**: col 1 = frequency (cm⁻¹), col 2 = intensity | cm⁻¹, arb. |
| `dipole.dat.gz`, `energy.dat.gz` | compressed copies (what git keeps; `np.loadtxt` reads them directly) | |

Load any `.dat` with `np.loadtxt("dipole.dat")`. Lines starting with `#` are
skipped automatically.

---

## 5. Analysis and figures

### Sweeps (campaigns)

A campaign is a set of related runs in one folder, with a script that re-creates
it and a script that plots it. The first one is the CO₂ λ sweep:

```bash
bash scripts/campaigns/co2_lambda_sweep.sh nep     # 17 NEP runs, ~15 min
bash scripts/campaigns/co2_lambda_sweep.sh pyscf   # 5 PySCF runs in parallel, ~23 min
python scripts/plot_co2_sweep.py runs/co2/2026-10-02_lambda_sweep
```

`plot_co2_sweep.py` writes to `results/co2/<campaign>/`:

| File | Shows |
|---|---|
| `ir_spectra.png` | stacked IR spectra vs λ, one panel per series, LP/UP marked |
| `polariton_branches.png` | LP and UP vs λ, overlaid on the group benchmark (NEP) and the QEDFT reference |
| `rabi_splitting.png` | Ω_R = UP − LP vs λ, with the same references |
| `peaks.csv` | every run's LP, UP, Ω_R and frequency resolution |

Peaks are found exactly as in the group benchmark: the two strongest maxima in
1200–3300 cm⁻¹ of the dipole_x spectrum. Runs are grouped into series by folder
name (`*_chi`, `*_nochi`, `*_bare`), and the bare run is λ = 0 for each series.
Incomplete runs are skipped with a message.

The H₂O sweep works the same way:
`bash scripts/campaigns/h2o_lambda_sweep.sh`, then
`python scripts/plot_h2o_sweep.py runs/h2o/2026-10-02_lambda_sweep` (about 7 min,
PySCF only). It uses a zero-padded, unwindowed FFT with a 50% height rule for
calling a split (see the script's docstring), because H₂O splittings are close to
the 800-step resolution.

The two-water **separation scan** (2 H₂O at R = 4, 6, 8, 10 Å, λ = 0.2, χ off) runs
in two batches of four, about 20 min each:
`bash scripts/campaigns/h2o_N2_separation_scan.sh cavity`, then `... bare`, then
`python scripts/plot_h2o_N2_separation.py runs/h2o_N2/2026-11-18_separation_scan`.
It plots the splitting vs R against 1× and √2× the single-water value, and the bare
bend vs R against the single-water bend (`results/h2o_N2/<campaign>/`).

**Molecule motion:** `python scripts/molecule_motion.py runs/<molecule>/<campaign>`
prints, per molecule, the largest rotation of its axis, the largest tilt from the
cavity polarization, the centre-of-mass drift and (for clusters) the closest and
farthest centre-to-centre distance. Molecules in a tilted field swing back and forth,
so it reports the largest swing, not the final angle. It needs `position.dat` or
`md.traj`, which only exist on the machine that ran the job; the separation-scan plot
script saves these numbers in `peaks.csv`.

**Energy check:** before trusting a new set of runs, run
`python scripts/check_energy.py runs/<molecule>/<campaign>`. It reports how well the
total energy (molecule + cavity) is conserved. ~1% fluctuation and < 0.5% drift is
good. All 29 runs from 2026-10-02 pass at the 0.5 fs timestep. md.log's `Etot`
does *not* include the cavity energy, so don't judge conservation from md.log alone.

For a new sweep, copy `scripts/campaigns/co2_lambda_sweep.sh` and change the
`CAMPAIGN` name and λ values.

**Long PySCF runs:** if Claude starts them, they get stopped after about 30 minutes.
Keep each batch under that, or run longer batches yourself in a terminal you
leave open.

- Write analysis scripts in `scripts/` and point them at run folders. For example,
  `scripts/compare_bend_hanning.py` compares a bare and a cavity spectrum:
  ```bash
  cd runs/h2o && python ../../scripts/compare_bend_hanning.py
  ```
- Save figures you want to keep in `results/<molecule>/`, and reference them from
  `reports/vsc_report.tex`. It already looks in `results/co2/` and `results/h2o/`.
- For notebooks, run `jupyter lab` inside the `vsc` environment. In VS Code,
  select the **vsc** interpreter.

### Physics tips

- **Rabi splitting** Ω_R = UP − LP. Compare a bare run with a cavity run at the
  same settings and find the two peaks either side of the bare peak.
- **Spectral resolution** is about 33,356 / (steps × dt [fs]) cm⁻¹. The default
  2000 × 0.5 fs gives about 33 cm⁻¹, which is fine for H₂O's ~125 cm⁻¹ splitting.
  For small splittings (small λ), use `--steps 8000` or more.
- **`infrared -m ase` only uses the x-component of the dipole** (`dipole.dat`
  column 3). So orient molecules so the mode you care about has its dipole
  along **x**, and polarize the cavity along x (`lambda_vector: [[1,0,0]]`). Both
  presets do this: CO₂ lies along x, and H₂O (`geometries/h2o-single-x.xyz`) has
  its symmetry axis along x, which is the bend's dipole direction.
  - The older H₂O runs (`runs/h2o/pyscf`, `runs/h2o/pyscf_cavity`) used the
    z-oriented `h2o-single.xyz`. Their `spectrum_ase.dat` files have been
    recomputed from the z column (see the header line). The Hanning analysis
    (`compare_bend_hanning.py`, 125 cm⁻¹ splitting) always read z directly and
    was unaffected.
  - Quick check for any run:
    `python -c "import numpy as np; print(np.loadtxt('dipole.dat')[:,2:5].std(0))"`.
    The largest value should be x.
- Converting cavity frequency: ω[a.u.] = ω[cm⁻¹] / 219474.63. `--omega` does this
  for you.
- **Photon start.** Cavity runs with the pyscf driver start the photon *relaxed*,
  q0 = λ(ê·μ)/ω, where μ is the dipole of the starting geometry from a PySCF single point
  (same xc/basis as the run). `run.py` computes it and records it in `run_info.json`
  under `photon_start`. Starting at q = 0 instead kicks a polar molecule (water) with
  energy ½(λμ)², drives it 20–30× harder and shifts the polaritons by 10–50 cm⁻¹
  (`reports/2026-11-18_weekly_report.pdf`). Use `--q0-zero` only to reproduce runs from
  before 2026-11-18; `--set qa0=...` sets it by hand. Other drivers keep q = 0.
- **Predict before running.** `scripts/harmonic_cavity.py GEOM XC BASIS --omega CM
  --lam ... --dt 0.5` gives the polariton frequencies (and photon fraction) of the
  same Hamiltonian in the linear limit, in seconds once its Hessian is cached. With
  `--dt` it also prints what velocity-Verlet MD at that timestep will show (O–H
  stretches come out ~0.5% high at 0.5 fs). Low-temperature MD has matched it within
  a few cm⁻¹ for one water and for the H-bonded dimer.
- **Clusters (2+ molecules).** Start from `scripts/normal_mode_start.py` (kT in every
  vibration) and read spectra with `scripts/spectrum_xyz.py` (all three dipole
  components), since `infrared -m ase` uses x only. For the H-bonded dimer,
  `scripts/hbond_dimer_md.py` tracks the H-bond and gives per-bond spectra.

---

## 6. Adding things

- **A new molecule:** put the `.xyz` in `geometries/`, then create
  `configs/molecules/<name>.json`:
  ```json
  {
      "xyz_file": "geometries/<name>.xyz",
      "omega_cm": 1650,
      "lambda_vector": [[0, 0, 1]]
  }
  ```
  After that, `python scripts/run.py <name> pyscf ...` works.
- **Several molecules (clusters):** `scripts/make_cluster.py` copies a molecule's
  geometry N times, aligned, at separation R (centre to centre), and names the file
  after what it is:
  ```bash
  python scripts/make_cluster.py h2o 2 4 6 8 10    # -> geometries/h2o_N2_headtail-x_R<R>A.xyz
  python scripts/make_cluster.py h2o 3 8 --arrangement sidebyside
  ```
  `headtail` shifts copies along x (the dipole and polarization axis), `sidebyside`
  along y. Each N gets its own molecule preset, e.g. `configs/molecules/h2o_N2.json`
  (default R = 8 Å), so its runs land in their own folder, `runs/h2o_N2/`. Pick another
  separation with `--set xyz_file=geometries/h2o_N2_headtail-x_R4.0A.xyz --name R4.0`
  (always put R in `--name` so the folder says which geometry it used).
- **A new driver preset,** such as a PBE variant: copy `configs/drivers/pyscf.json`
  to `configs/drivers/pyscf_pbe.json` and edit it. It then shows up as the
  driver `pyscf_pbe`.
- **Molecule-specific driver settings** go inside the molecule file under the
  driver's name. See the `"nep"` block in `co2.json`.
- **Changing defaults for everything:** edit `configs/defaults.json`.

---

## 7. NEP models

The `nep` driver for CO₂ uses the NEP models (energy, dipole, polarizability)
that ship with the group code:

```
<code repo>/tests/e2e/no-polar/mlip/models/nep-{energy,dipole,polar}.txt
```

`configs/molecules/co2.json` points at them as `{code}/tests/...`, where `{code}`
is the chosen code's folder, so a `git pull` there picks up any updated models.
The files are identical in `cboamd` and `polaritonic_deep_md`. They reproduce the older `runs/co2/nep` run exactly.
They're the models the group's own tests and Bonini-comparison benchmarks use.
Yli's production models (`/mnt/home/yli11/...` on the cluster) may differ. To
use other models, drop them in `large/models/` and override with
`--set nep_pot=... --set nep_dip=... --set nep_pol=...`.

NEP runs print an ASE `FutureWarning` about `ignore_bad_restart_file`. It's
harmless.

---

## 8. Keeping the group code up to date (and safe)

Update:

```bash
cd ~/"Flick Group Code/cboamd" && git pull --ff-only
cd ~/"Flick Group Code/polaritonic_deep_md" && git pull --ff-only
```

- Both code repos have a **local lock**: commits and pushes are blocked on this
  machine, but pulling works.
  - Override once: `git commit --no-verify ...`
  - Remove: `rm .git/hooks/pre-commit .git/hooks/pre-push` in that repo
- **Never edit or run inside either code repo.** `cboamd` writes its outputs into
  whatever folder it's run from. `run.py` always runs in a folder under `runs/`.
- Every run records the code and its commit in `run_info.json`. If results change
  after a `git pull`, compare commits:
  `git -C ../cboamd log --oneline <old>..<new>`.
- To check that two runs agree (e.g. after switching code or pulling), use
  `python scripts/compare_runs.py OLD_RUN NEW_RUN`. `scripts/campaigns/code_check.sh`
  is the check that the public `cboamd` reproduces the earlier runs.

---

## 9. Saving your work (git)

```bash
cd ~/"Flick Group Code/VSC_Molecular_Dynamics"
git add runs/h2o/2026-09-29_pyscf_cav_w1584_lam0.1 results/h2o/new_plot.png
git commit -m "H2O cavity run lambda=0.1"
git push
```

- **What git keeps from a run:** `in.json`, `settings.json`, `run_info.json`,
  and `dipole.dat.gz` + `energy.dat.gz`, compressed copies that `run.py` writes
  when a run finishes. That's enough to regenerate every spectrum, peak and plot
  from a fresh clone (the plot scripts read the `.gz` files when the `.dat` files
  are missing). A 10,000-step run is about 0.5 MB in git instead of about 10 MB.
- **What stays only on your laptop:** all full `.dat` outputs, `md.traj`,
  `run.log` / `md.log` and `velocities.xyz` (`.gitignore` skips them under
  `runs/`). Nothing is deleted. To push one on purpose, use `git add -f <file>`.
- Runs committed before 2026-10-02 keep their older, fuller set of tracked files.
- **Commit:** run folders with small outputs, figures, scripts, configs and reports.
- **Don't commit** anything over about 50 MB (GitHub blocks files over 100 MB).
  Move big trajectories to `large/` and keep only the `.dat` files and
  `spectrum_ase.dat` in the run folder.
- Check sizes before committing with `du -sh runs/*/*`.
- Delete failed or test runs before committing: `rm -rf runs/co2/<bad-run>`.

---

## 10. Troubleshooting

| Symptom | Fix |
|---|---|
| `ImportError ... scipy` / `_spropack` | You're in base Anaconda. Run `conda activate vsc`. |
| `'cboamd' not found in .../bin` | The chosen code isn't installed in its env (§2), or the env path in `configs/codes.json` is wrong. |
| `driver 'ff' is not available in --code cboamd` | The public code has no `ff` driver. Add `--code pdm`. |
| `... already exists; use --name` | Same run already done today. Add `--name v2`. |
| `warning: nep_pot not found` | Model path is wrong; check that the code repo is where `configs/codes.json` says (§7). |
| Run crashed partway | Read `run.log` in the run folder, then delete the folder and re-run. |
| `... is locked` | You tried to commit in a group code repo. Commit in your own repo instead. |
| Claude can't see a folder | macOS blocks Desktop, Documents and Downloads. Keep projects under `~/Flick Group Code/`. |
| Results differ after updating the code | Compare `code.commit` (older runs: `polaritonic_deep_md.commit`) in each run's `run_info.json`, then run `scripts/compare_runs.py`. |
