#!/bin/bash
# Hydrogen-bonded water dimer: does the H-bond show in the IR, and what does the
# cavity do to it?
#
#   2 H2O, trans-linear H-bonded dimer relaxed with B3LYP/cc-pVDZ
#     (scripts/make_hbond_dimer.py; O...O 2.88 A; see results/h2o_N2/2026-12-17_hbond_dimer)
#   starting motion: 50 K over the 12 internal motions, seed 1
#     (scripts/add_velocities.py -> geometries/h2o_N2_hbond_b3lyp_ccpvdz_T50K_s1.xyz)
#   B3LYP/cc-pVDZ, chi off, 4000 steps (2 ps, 17 cm^-1 resolution)
#   spectra: scripts/spectrum_xyz.py (all three dipole components; infrared -m ase only
#   uses x, so its spectrum_ase.dat is not meaningful here)
#
# Test (2026-12-17, 400 steps, 2 threads alongside other jobs): 2.0 s/step, energy
# fluct 0.8% drift -0.06%, H-bond kept (O...O 2.76-2.91 A), O-H band ~3660 unresolved.
#
# Bare 50 K run (2026-12-17, 3126 s = 0.78 s/step, 4 threads, alone): energy fluct 0.7%.
# The trans-linear H-bond holds only 0.18 ps; then the dimer rocks between H1->O3 and
# H4->O0 (each water half-donating, ~0.35 ps period, O...O 2.66-2.91 A), so the bonded
# O-H red shift averages away (O-H bands at 3735 / 3839, like free water). Bends: donor
# 1657, acceptor 1669. 50 K (~1.2 kcal/mol over 12 motions) is above the dimer's low
# (< 1 kcal/mol) donor-acceptor rearrangement barriers. See scripts/hbond_dimer_md.py.
#
# Next (mode "next", three runs in parallel, 2 threads each, ~1.5 h):
#   T10K bare             same structure, 10 K: does the H-bond hold, and where is the
#                         bonded O-H in MD (harmonic 3648; 3639 in the first 0.18 ps at 50 K)?
#   T10K cavity at 3645   lambda 0.2, cavity on the bonded O-H (polarization x = the H-bond axis)
#   T50K cavity at 1665   lambda 0.2, cavity on the bends (MD 1657 / 1669), same start as the
#                         50 K bare run: does the cavity change the H-bond rocking?
#                         (one trajectory each, so only a first look; chaos makes single
#                         trajectories diverge, real rates need several seeds)
#
# Result of "next" (2026-12-17): the 10 K run rocks too (first swap 0.28 ps). Cause: on
# B3LYP/cc-pVDZ a doubly H-bonded cyclic dimer (O...O 2.77 A) lies 0.32 kcal/mol BELOW
# trans-linear, a basis-set (BSSE) artefact. With B3LYP/aug-cc-pVDZ the cyclic form is
# 0.70 kcal/mol ABOVE (literature ~0.7) and the dimer matches the references
# (O...O 2.911 A, De 4.71 kcal/mol, bonded O-H shift -122). So the cc-pVDZ dimer runs
# are kept but superseded; H-bonded MD uses aug-cc-pVDZ (1.4 s/step alone, 4 threads).
#
# Mode "aug" (revised after the review on 2026-12-17; four runs, 2 threads each,
# overnight ~3-4 h), B3LYP/aug-cc-pVDZ, starts from scripts/normal_mode_start.py
# (every vibration gets kT, so peak heights follow IR strengths):
#   NM10K bare                 does the H-bond hold? bonded O-H in MD (harmonic 3674)
#   NM50K bare                 does it hold with more energy (H-bond dynamics)?
#   NM10K cavity 3674, lam 0.1 linear model: 3526 (LP, 51% photon), 3804 / 3913 (UP shared
#                              with the free O-H stretches)
#   NM10K cavity 3674, lam 0.2 linear model: LP 3391 (51% photon), 3834, UP 4071
#                              -> a "3400" peak here is the LOWER POLARITON, not the H-bond network
# Predictions: python scripts/harmonic_cavity.py geometries/h2o_N2_hbond_b3lyp_aug-cc-pvdz.xyz \
#                  b3lyp aug-cc-pvdz --omega 3674 --lam 0.05 0.1 0.2
# The bend cavity was dropped: along x the dimer's bends have only ~5% of the bonded
# O-H's IR strength, and at lam 0.2 the photon mixes with the 150-180 cm^-1 H-bond modes.
#
# Result of "aug" (2026-12-18; bare runs 4.8 h, cavity runs 10.8 h, 4 x 2 threads):
#   energy ok in all (fluct 0.6-1.3%, drift < 0.11%). The H-bond holds 100% of the 2 ps
#   in every run (no swaps; O...O 2.914 A mean at 10 K, 2.926 at 50 K, range 2.79-3.11).
#   Bonded O-H 3693 (10 K), 3704 (50 K: weaker average H-bond, blue shift). Bends 1617.
#   Cavity lam 0.1: 3545 / 3816 / 3933.  lam 0.2: LP 3410, UP 4096 (+ free O-H 3918).
#   All within 9 cm^-1 of the linear model once the dt = 0.5 fs Verlet shift (+0.5% at
#   3674) is applied: python scripts/harmonic_cavity.py ... --dt 0.5. The cavity (chi off)
#   leaves O...O, bends and H-bond modes unchanged.
#   Figures: python scripts/plot_h2o_N2_hbond_cavity.py -> cavity_aug_NM.png, peaks_aug_NM.csv
#
# Usage (from the repo root, in the vsc env):
#   bash scripts/campaigns/h2o_N2_hbond_dimer.sh bare      # done
#   bash scripts/campaigns/h2o_N2_hbond_dimer.sh next      # done (cc-pVDZ, superseded)
#   bash scripts/campaigns/h2o_N2_hbond_dimer.sh aug       # done 2026-12-18
# Then:
#   python scripts/hbond_dimer_md.py runs/h2o_N2/2026-12-17_hbond_dimer/*
#   python scripts/spectrum_xyz.py runs/h2o_N2/2026-12-17_hbond_dimer/* --plot
set -e
cd "$(dirname "$0")/../.."
CAMPAIGN=${CAMPAIGN:-2026-12-17_hbond_dimer}
XYZ=geometries/h2o_N2_hbond_b3lyp_ccpvdz_T50K_s1.xyz
XYZ10=geometries/h2o_N2_hbond_b3lyp_ccpvdz_T10K_s1.xyz
COMMON="--steps 4000 --campaign $CAMPAIGN --set xc=b3lyp"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
case ${1:-bare} in
bare)
    python scripts/run.py h2o_N2 pyscf --steps 4000 --campaign $CAMPAIGN \
        --set xyz_file=$XYZ --set xc=b3lyp --name hbond_b3lyp_ccpvdz_T50K_bare ;;
next)
    export OMP_NUM_THREADS=2
    python scripts/run.py h2o_N2 pyscf $COMMON --set xyz_file=$XYZ10 \
        --name hbond_b3lyp_ccpvdz_T10K_bare &
    python scripts/run.py h2o_N2 pyscf $COMMON --set xyz_file=$XYZ10 \
        --cavity --lam 0.2 --omega 3645 --name hbond_b3lyp_ccpvdz_T10K &
    python scripts/run.py h2o_N2 pyscf $COMMON --set xyz_file=$XYZ \
        --cavity --lam 0.2 --omega 1665 --name hbond_b3lyp_ccpvdz_T50K &
    echo "3 runs started (progress: tail runs/h2o_N2/$CAMPAIGN/*/md.log)"
    wait
    echo "all done" ;;
aug)
    export OMP_NUM_THREADS=2
    A="--steps 4000 --campaign $CAMPAIGN --set xc=b3lyp --set basis=aug-cc-pvdz"
    G=geometries/h2o_N2_hbond_b3lyp_aug-cc-pvdz
    python scripts/run.py h2o_N2 pyscf $A --set xyz_file=${G}_NM10K_s1.xyz \
        --name hbond_b3lyp_aug_NM10K_bare &
    python scripts/run.py h2o_N2 pyscf $A --set xyz_file=${G}_NM50K_s1.xyz \
        --name hbond_b3lyp_aug_NM50K_bare &
    python scripts/run.py h2o_N2 pyscf $A --set xyz_file=${G}_NM10K_s1.xyz \
        --cavity --lam 0.1 --omega 3674 --name hbond_b3lyp_aug_NM10K &
    python scripts/run.py h2o_N2 pyscf $A --set xyz_file=${G}_NM10K_s1.xyz \
        --cavity --lam 0.2 --omega 3674 --name hbond_b3lyp_aug_NM10K &
    echo "4 runs started (progress: tail runs/h2o_N2/$CAMPAIGN/*aug*/md.log)"
    wait
    echo "all done" ;;
esac
