#!/bin/bash
# Single-water lambda sweep with the relaxed photon start (run.py default since
# 2026-12-17), 4000 steps (2 ps, 8 cm^-1 resolution). Replaces the q = 0 sweep of
# 2026-10-02 (800 steps, Rabi ~ 1265 lambda), which was outside the linear regime.
#
#   H2O, PySCF LDA/cc-pVDZ, chi neglected, cavity at the bend (1584 cm^-1) along x
#   lambda = 0.05, 0.1, 0.15, 0.2, 0.25, 0.3 (+ one bare run), all 7 in parallel
# Cost: cavity runs ~0.3-0.5 s/step with 6 in parallel -> ~25-35 min: run the cavity
# half in your own terminal. Bare run alone ~10-15 min.
#
# 2026-12-17: the first attempt ran all 7 together alongside other jobs and was too
# slow for a Claude background job; the 6 cavity runs were stopped at ~0.5 ps and are
# left as they were (folders ..._nochi, incomplete; plot_h2o_sweep.py skips them).
# The full cavity runs are named ..._2ps_nochi.
#
# Usage (from the repo root, in the vsc env):
#   bash scripts/campaigns/h2o_lambda_sweep_relaxed.sh cavity   # 6 cavity runs
#   bash scripts/campaigns/h2o_lambda_sweep_relaxed.sh bare     # 1 bare run
# Then:
#   python scripts/plot_h2o_sweep.py runs/h2o/2026-12-17_lambda_sweep_relaxed
set -e
cd "$(dirname "$0")/../.."
CAMPAIGN=${CAMPAIGN:-2026-12-17_lambda_sweep_relaxed}
export OMP_NUM_THREADS=1
WHAT=${1:-cavity}
if [[ $WHAT == cavity ]]; then
    for LAM in 0.05 0.1 0.15 0.2 0.25 0.3; do
        python scripts/run.py h2o pyscf --cavity --lam $LAM --steps 4000 --campaign $CAMPAIGN --name 2ps_nochi &
    done
    wait
elif [[ $WHAT == bare ]]; then
    python scripts/run.py h2o pyscf --steps 4000 --campaign $CAMPAIGN --name bare
fi
