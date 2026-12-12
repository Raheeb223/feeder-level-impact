#!/usr/bin/env bash
# Full regeneration after the base-profile fix (PGCB demand already includes load shedding).
# Order: network inputs -> Simscape -> validation/tuning -> r3 runs -> r2 runs -> v2 runs -> analyses.
# Usage (from the repository root): bash code/rerun_all_r3.sh  (log: results/v2/rerun_all.log)
set -euo pipefail
cd "$(dirname "$0")"
ML=${MATLAB:-matlab}
step() { echo; echo "=== $(date '+%F %T') $*"; }
runs() { local d=$1; shift; step "run_v2 [$d] $*"; RUNS_DIR=../results/v2/$d python run_v2.py "$@" | tee -a ../results/v2/${d}.log | grep -E "jobs|FAILED" || true; }
step garage_pcc;          python garage_pcc.py
step generalise_v2;       python generalise_v2.py
step "Simscape PQ";       (cd simulink && "$ML" -batch "run_pq_v2; verify_simscape; export_simulink_figures_v2; run_superpos_r3")
step superpos_r3;         python superpos_r3.py
step verify_chargerA;     python verify_chargerA.py
runs runs_r2 val
step "tune r2";           python analyse_r2.py tune
runs runs_r3 r3valR
step "tune ratio";        python tune_ratio_r3.py
runs runs_r3 r3base r3allA r3big r3stress r3pq r3voll r3eta r3tau r3pool r3tunR r3shift
step multi_garage_lv;     NPROC=4 python multi_garage_lv.py
runs runs_r2 tuned r2main r2rep hdiv online
step "LP_M=1e3 check";    LP_M=1e3 RUNS_DIR=../results/v2/runs_M1e3_old python run_v2.py main | grep -E "jobs|FAILED" || true
runs runs main dtbus approx N stress highload location lv phase vsub feeder pareto replicate replicate2 diverse shift eff ensemble feeders taskB
step "done runs"
step "numbers, tables and figures"
python macros_v2.py
python field_test_v2.py
python analyse_r2.py macros
python analyse_r3.py
python ml_splits.py
python figures_v2.py feeder framework garage ml spectra profiles strategies pq thermal pareto sens convergence general
step "done"
