# Fallback for run_all.m: the steps after the Simulink/PQ phase, each in a fresh MATLAB session,
# with up to three tries per step. Finished steps leave logs/steps_done/<id>.ok and are skipped
# when the script is started again (delete logs/steps_done to start from the beginning).
# Prerequisite: the first part of run_all.m (data, validation, run_pq_study, run_pq_extensions)
# has completed. Usage (PowerShell, from any folder):
#   powershell -ExecutionPolicy Bypass -File code\run_steps.ps1 [-Matlab "C:\Program Files\MATLAB\R2023a\bin\matlab.exe"]
param([string]$Matlab = "matlab")
$root = Split-Path -Parent $PSScriptRoot
$steps = @(
  "write_assumptions(root)",
  "deembed_base(root)",
  "residential_shape(root)",
  "run_montecarlo(root)",
  "verify_thermal(root)",
  "run_scenarios(root, [], {'_de100'})",
  "run_scenarios(root, [], {'_de50'})",
  "run_scenarios(root, [], {'_de25'})",
  "run_scenarios(root, [], {'_de75'})",
  "run_scenarios(root, [], {'_ecal'})",
  "run_scenarios(root, [], {'_ecalL'})",
  "run_scenarios(root, [], {'_host'})",
  "run_scenarios_p1(root, [], {'_v103'})",
  "run_scenarios_p1(root, [], {'_v105'})",
  "run_scenarios_p1(root, [], {'_res'})",
  "run_scenarios_p1(root, [], {'_f69'})",
  "run_scenarios_p1(root, [], {'_strat'})",
  "run_scenarios_p1(root, [], {'_taper'})",
  "run_garage(root)",
  "analyse_hosting(root)",
  "analyse_statistics(root)",
  "lp_vs_qp(root, 30)",
  "run_sobol(root)",
  "validate_assumptions(root)",
  "analyse_field_test(root)",
  "run_sensitivity(root)",
  "make_figures(root)",
  "make_macros(root)",
  "make_circuit_figure(root)",
  "make_graphical_abstract(root)",
  "export_simulink_figures(root)",
  "copyfile(fullfile(root, 'figures', '*.pdf'), fullfile(root, 'paper', 'figures'))"
)
$done = Join-Path $root "logs\steps_done"
$runner = Join-Path $root "code\run_step.m"
for ($i = 0; $i -lt $steps.Count; $i++) {
  $id = "{0:D2}" -f ($i + 1)
  if (Test-Path "$done\$id.ok") { continue }
  for ($try = 1; $try -le 3; $try++) {
    $env:JEV_STEP = $steps[$i]; $env:JEV_ID = $id
    & $Matlab -batch "run('$runner')" | Out-Null
    if (Test-Path "$done\$id.ok") { Write-Output "step $id ok (try $try): $($steps[$i])"; break }
    Write-Output "step $id FAILED (try $try): $($steps[$i])"
  }
  if (-not (Test-Path "$done\$id.ok")) { Write-Output "giving up at step $id"; exit 1 }
}
Write-Output "all steps done"
