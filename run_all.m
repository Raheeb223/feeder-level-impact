%RUN_ALL  Reproduce every result, table, figure and LaTeX macro of the study.
%   From the project root:   matlab -batch "run_all"
%   Requirements: MATLAB R2023a+, Simulink, Simscape, Simscape Electrical
%   (Specialized Power Systems), Optimization Toolbox (linprog),
%   Statistics and Machine Learning Toolbox, Parallel Computing Toolbox
%   (optional: speeds up the Monte Carlo; runs serially without it).
%   All random numbers come from fixed seeds (ev_parameters.m: E.seed; the
%   Simulink charger draws use pq_config.m: cfg.seed).

root = fileparts(mfilename('fullpath'));
if isempty(root), root = pwd; end
addpath(fullfile(root, 'code'), fullfile(root, 'code', 'simulink'));
for d = {'results', 'figures', 'logs', fullfile('paper', 'figures')}
    if ~exist(fullfile(root, d{1}), 'dir'), mkdir(fullfile(root, d{1})); end
end
logFile = fullfile(root, 'logs', ['run_all_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) '.log']);
diary(logFile); diary on;
tAll = tic;
fprintf('run_all started %s\n', char(datetime('now')));

fprintf('\n== Phase 2: data ==\n');
download_data(root);                 % no-op if raw files are present
prepare_data(root);

fprintf('\n== Phase 3: IEEE 33-bus validation ==\n');
validate_ieee33(root);
validate_ieee69(root);       % revision R1: IEEE 69-bus base case (P1.2)

fprintf('\n== Phase 5: Simulink / Simscape Electrical PQ study ==\n');
E0 = ev_parameters();
ctx0 = mc_context(root, E0);
run_pq_study(root, ctx0.Srated(ctx0.refBus)*1e3);
run_pq_extensions(root, ctx0.Srated(ctx0.refBus)*1e3);   % IEC 61000-3-2, diversity, background, EMF sweep (P1.5, P1.7)

fprintf('\n== Phase 2: assumptions register ==\n');
write_assumptions(root);

fprintf('\n== Revision R1: existing E3W load in the 2023 base profile ==\n');
deembed_base(root);
residential_shape(root);     % residential base-load shape (P1.3)

fprintf('\n== Phase 4: Monte Carlo ==\n');
run_montecarlo(root);
verify_thermal(root);        % revision R1: thermal-model benchmarks (P1.8; uses the mean S1 load profile)

fprintf('\n== Revision R1: de-embedded base, energy-calibrated and 0-500 %% runs ==\n');
run_scenarios(root);
fprintf('\n== Revision R1, step P1: voltage, 69-bus, residential, strategies, taper ==\n');
run_scenarios_p1(root);
fprintf('\n== Revision R1: garage hotspot and hosting capacity ==\n');
run_garage(root);
analyse_hosting(root);

fprintf('\n== Revision R1, step P1: statistics, LP accuracy, Sobol ==\n');
analyse_statistics(root);
lp_vs_qp(root, 30);
run_sobol(root);
validate_assumptions(root);   % revision R2: plausibility checks of assumed parameters
analyse_field_test(root);     % revision R2: road test of one E3W (battery current, full charge to cut-off)

fprintf('\n== Phase 6: sensitivity ==\n');
run_sensitivity(root);

fprintf('\n== Phase 7: figures and macros ==\n');
make_figures(root);
make_macros(root);
make_circuit_figure(root);   % circuitikz diagram of the Simulink garage model
make_graphical_abstract(root);   % single-panel graphical abstract (TikZ, numbers from macros)
export_simulink_figures(root);   % Simulink block diagrams of the test circuits (Appendix A)
copyfile(fullfile(root, 'figures', '*.pdf'), fullfile(root, 'paper', 'figures'));

p = gcp('nocreate'); if ~isempty(p), delete(p); end
writematrix(toc(tAll)/60, fullfile(root, 'results', 'runtime_run_all_min.csv'));
fprintf('\nrun_all finished in %.1f min\n', toc(tAll)/60);
diary off;
