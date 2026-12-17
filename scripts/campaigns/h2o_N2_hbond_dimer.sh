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
# Usage (from the repo root, in the vsc env):
#   bash scripts/campaigns/h2o_N2_hbond_dimer.sh bare      # done
#   bash scripts/campaigns/h2o_N2_hbond_dimer.sh next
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
esac
