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
# Usage (from the repo root, in the vsc env; ~2 h each):
#   bash scripts/campaigns/h2o_N2_hbond_dimer.sh bare
#   (cavity runs are added once the bare run gives the dimer's bend and bonded O-H
#    frequencies to tune the cavity to)
# Then:
#   python scripts/spectrum_xyz.py runs/h2o_N2/2026-12-17_hbond_dimer/* --plot
#   python scripts/molecule_motion.py runs/h2o_N2/2026-12-17_hbond_dimer
set -e
cd "$(dirname "$0")/../.."
CAMPAIGN=${CAMPAIGN:-2026-12-17_hbond_dimer}
XYZ=geometries/h2o_N2_hbond_b3lyp_ccpvdz_T50K_s1.xyz
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
case ${1:-bare} in
bare)
    python scripts/run.py h2o_N2 pyscf --steps 4000 --campaign $CAMPAIGN \
        --set xyz_file=$XYZ --set xc=b3lyp --name hbond_b3lyp_ccpvdz_T50K_bare ;;
esac
