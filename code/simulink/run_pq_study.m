function PQ = run_pq_study(root, Str)
%RUN_PQ_STUDY  Phase 5: Simscape Electrical (SPS) charger-cluster PQ study.
%   Builds and simulates charger clusters of types A and B for N in
%   cfg.Nlist, evaluates harmonics against IEEE 519-2022 and stores
%   per-charger harmonic ratios used for the IEEE C57.110 ageing feedback.
if nargin < 1, root = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
cfg = pq_config(Str);
mdir = fullfile(root, 'code', 'simulink', 'models');
if ~exist(mdir, 'dir'), mkdir(mdir); end
rows = {}; S = struct();
types = 'AB';
for ty = types
    if ty == 'A', cfg.Tstop = cfg.TstopA; else, cfg.Tstop = cfg.TstopB; end
    for N = cfg.Nlist
        t0 = tic;
        [mdl, info] = build_charger_cluster(N, ty, cfg);
        out = sim(mdl);
        M = pq_metrics(out, cfg, info);
        M.simTime_s = toc(t0);
        save_system(mdl, fullfile(mdir, [mdl '.slx']));
        if ty == 'A' && N == max(cfg.Nlist)
            % canonical model requested in the study protocol
            save_system(mdl, fullfile(root, 'code', 'simulink', 'charger_cluster.slx'));
        end
        close_system(mdl, 0);
        S.(sprintf('%s_N%d', ty, N)) = M;
        rows(end+1, :) = {ty, N, M.Pgarage_kW, M.Pbat_kW, M.eta, M.THDi, M.TDD, M.lim_TDD, ...
            M.TDD_violation, M.n_violating_h, M.Ih_pct(3), M.Ih_pct(5), M.Ih_pct(7), M.Ih_pct(9), ...
            M.Ih_pct(11), M.Ih_pct(13), M.THDv, M.PF, M.DPF, M.Ineutral_rms, M.In_over_Iph, ...
            M.In_triplen_share, M.IscIL, M.THDi_tr, M.THDi_ch1, M.simTime_s}; %#ok<AGROW>
        fprintf('PQ %s N=%2d: P=%.1f kW eta=%.3f THDi=%.1f%% (lim %g) PF=%.3f DPF=%.3f THDv=%.2f%% In/Iph=%.2f (%.0fs)\n', ...
            ty, N, M.Pgarage_kW, M.eta, M.THDi, M.lim_TDD, M.PF, M.DPF, M.THDv, M.In_over_Iph, M.simTime_s);
    end
end
T = cell2table(rows, 'VariableNames', {'Charger', 'N', 'Pgrid_kW', 'Pbattery_kW', 'Efficiency', ...
    'THDi_pct', 'TDD_pct', 'TDD_limit_pct', 'TDD_violation', 'N_individual_violations', ...
    'I3_pct', 'I5_pct', 'I7_pct', 'I9_pct', 'I11_pct', 'I13_pct', 'THDv_pct', 'PF', 'DPF', ...
    'Ineutral_A', 'In_over_Iphase', 'Neutral_triplen_share', 'Isc_over_IL', ...
    'THDi_transformer_pct', 'THDi_single_charger_pct', 'SimTime_s'});
writetable(T, fullfile(root, 'results', 'pq_summary.csv'));
% spectra table (harmonics 1..50, % of fundamental, garage feeder)
h = (1:50)';
spec = table(h);
lims = S.(sprintf('A_N%d', max(cfg.Nlist))).lim_individual;
for ty = types
    for N = cfg.Nlist
        spec.(sprintf('%s_N%d', ty, N)) = S.(sprintf('%s_N%d', ty, N)).Ih_pct_of_IL;
    end
end
spec.IEEE519_limit_maxN = lims;
writetable(spec, fullfile(root, 'results', 'pq_spectra.csv'));
% per-charger harmonic ratios r_h(N) for the ageing feedback
harm.h = h;
for ty = types
    r = zeros(50, numel(cfg.Nlist));
    for j = 1:numel(cfg.Nlist)
        r(:, j) = S.(sprintf('%s_N%d', ty, cfg.Nlist(j))).Ih_pct / 100;
    end
    harm.(ty).N = cfg.Nlist; harm.(ty).r = r;
end
harm.etaA = mean(T.Efficiency(strcmp(T.Charger, 'A')));
harm.etaB = mean(T.Efficiency(strcmp(T.Charger, 'B')));
harm.DPF_A = mean(T.DPF(strcmp(T.Charger, 'A')));
harm.DPF_B = mean(T.DPF(strcmp(T.Charger, 'B')));
harm.cfg = cfg;
save(fullfile(root, 'results', 'pq_harmonic_ratios.mat'), 'harm');
save(fullfile(root, 'results', 'pq_results.mat'), 'S', 'T', 'cfg');
PQ.T = T; PQ.S = S; PQ.harm = harm;
end
