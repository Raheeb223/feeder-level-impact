#!/usr/bin/env bash
# Resume rerun_all_r3.sh from the revision-2 runs (completed runs are cached).
set -euo pipefail
cd "$(dirname "$0")"
step() { echo; echo "=== $(date '+%F %T') $*"; }
runs() { local d=$1; shift; step "run_v2 [$d] $*"; RUNS_DIR=../results/v2/$d python run_v2.py "$@" | tee -a ../results/v2/${d}.log | grep -E "jobs|FAILED" || true; }
runs runs_r2 tuned r2main r2rep hdiv online
step "LP_M=1e3 check";    LP_M=1e3 RUNS_DIR=../results/v2/runs_M1e3_old python run_v2.py main | grep -E "jobs|FAILED" || true
runs runs main dtbus approx N stress highload location lv phase vsub feeder pareto replicate replicate2 diverse shift eff ensemble feeders taskB
step "done runs"
