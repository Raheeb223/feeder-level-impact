#!/usr/bin/env bash
# Post-run analyses, macros and figures (run after rerun_all_r3.sh).
set -uo pipefail
cd "$(dirname "$0")"
step() { echo; echo "=== $(date '+%F %T') $*"; }
run() { step "$*"; "$@" || echo "FAILED: $*"; }
run python verify_thermal_analytic.py
run python ml_surrogate.py
run python multi_garage.py
run python generalise_analysis.py
run python extra_analysis.py
run python ml_r3.py shift
run python macros_v2.py
run python analyse_r2.py macros
run python analyse_r3.py
run python field_test_v2.py
run python compare_measurements.py
run python figures_v2.py feeder framework garage ml spectra profiles strategies pq thermal pareto sens convergence general multi
step done
