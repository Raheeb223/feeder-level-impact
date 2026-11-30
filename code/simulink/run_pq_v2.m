function PQ = run_pq_v2(root)
%RUN_PQ_V2  Simscape Electrical model of the 10-vehicle garage on the DPDC garage DT (v2).
%   Network data come from the OpenDSS feeder model (results/v2/garage_pcc.json):
%     11 kV Thevenin at the garage DT terminal (feeder + substation) at its night-time voltage, DT nameplate from the DPDC GIS
%     (R, X from copper loss and %Z, Rm from the no-load loss, Lm from the magnetising current),
%     LV line from the explicit 4-wire geometry, night load of the DT's other customers.
%   Vehicles come from code/garage_model.py (results/v2/simulink/veh_<case>.csv).
%   Runs:
%     (1) garage clusters  MIX_N10 (main garage), A_N10 / B_N10 (all lead-acid with diode-bridge or
%         PFC chargers) and N = 5, 15, 20 for both technologies -> IEEE 519-2022 at the garage PCC
%     (2) every vehicle alone at its design point -> per-charger spectra (magnitude and phase
%         relative to its phase voltage) and the IEC 61000-3-2 Class A check
%     (3) EMF sweep of a 60 V and a 48 V charger A -> charging taper, efficiency, spectrum vs EMF
%     (4) charger B alone at 30-100 % of its rating -> spectrum vs power
%   Every model is saved to code/simulink/models_v2/ and can be opened in MATLAB.
if nargin < 1, root = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
addpath(fullfile(root, 'code')); addpath(fullfile(root, 'code', 'simulink'));
J = jsondecode(fileread(fullfile(root, 'results', 'v2', 'garage_pcc.json')));
cfg0 = pq_config(J.dt_kVA*1e3);
cfg0.Ssc = J.Ssc_hv_MVA*1e6;  cfg0.XR = J.XR_hv;
cfg0.trR = J.dt_Rpct/2/100;   cfg0.trX = J.dt_Xpct/2/100;     % per winding (pu)
cfg0.trRm = 1/(J.dt_NLL_W/(J.dt_kVA*1e3));                     % pu, from the no-load loss
cfg0.trLm = 1/(J.dt_imag_pct/100);                             % pu, from the magnetising current
cfg0.Rcable = J.lv_branch_R_ohm; cfg0.Lcable = J.lv_branch_L_H;
cfg0.Pbase = J.Pbase_night_kW*1e3; cfg0.Qbase = cfg0.Pbase*tan(acos(J.pf_base));
cfg0.ext.EcellDesign = 2.15;                                   % = params_v2 'Ecell_design'
cfg0.Vsrc_pu = J.Vhv_night_pu;   % night-time 11 kV voltage at the garage DT terminal (OpenDSS, base load)
vdir = fullfile(root, 'results', 'v2', 'simulink');
mdir = fullfile(root, 'code', 'simulink', 'models_v2');
if ~exist(mdir, 'dir'), mkdir(mdir); end
H = 50;

%% (1) garage clusters
cases = {'MIX_N10', 'A_N10', 'B_N10', 'A_N5', 'B_N5', 'A_N15', 'B_N15', 'A_N20', 'B_N20'};
rows = {}; S = struct();
for c = 1:numel(cases)
    veh = read_veh(fullfile(vdir, ['veh_' cases{c} '.csv']));
    cfg = cfg0; cfg.veh = veh; N = numel(veh.phase);
    if any(veh.type == 'B'), cfg.Tstop = cfg.TstopB; else, cfg.Tstop = cfg.TstopA; end
    ty = cases{c}(1); if ty == 'M', ty = 'M'; end
    t0 = tic;
    [mdl, info] = build_charger_cluster(N, ty, cfg);
    out = sim(mdl);
    M = pq_metrics(out, cfg, info); M.simTime_s = toc(t0);
    save_system(mdl, fullfile(mdir, ['garage_' cases{c} '.slx'])); close_system(mdl, 0);
    S.(cases{c}) = M;
    rows(end+1, :) = {cases{c}, N, M.Pgarage_kW, M.Pbat_kW, M.eta, M.THDi, M.TDD, M.lim_TDD, M.TDD_violation, ...
        M.n_violating_h, M.Ih_pct(3), M.Ih_pct(5), M.Ih_pct(7), M.Ih_pct(9), M.THDv, M.PF, M.DPF, ...
        M.Ineutral_rms, mean(M.Irms_phase), M.In_over_Iph, M.In_triplen_share, M.Isc, M.IL, M.IscIL, M.THDi_tr, M.simTime_s}; %#ok<AGROW>
    fprintf('%-8s P=%.2f kW eta=%.3f THDi=%.1f%% TDD lim %g PF=%.3f DPF=%.3f THDv=%.2f%% In=%.1f A (%.0fs)\n', ...
        cases{c}, M.Pgarage_kW, M.eta, M.THDi, M.lim_TDD, M.PF, M.DPF, M.THDv, M.Ineutral_rms, M.simTime_s);
end
T = cell2table(rows, 'VariableNames', {'Case', 'N', 'Pgrid_kW', 'Pbattery_kW', 'Efficiency', 'THDi_pct', ...
    'TDD_pct', 'TDD_limit_pct', 'TDD_violation', 'N_individual_violations', 'I3_pct', 'I5_pct', 'I7_pct', ...
    'I9_pct', 'THDv_pct', 'PF', 'DPF', 'Ineutral_A', 'Iphase_A', 'In_over_Iphase', 'Neutral_triplen_share', ...
    'Isc_A', 'IL_A', 'Isc_over_IL', 'THDi_transformer_pct', 'SimTime_s'});
writetable(T, fullfile(root, 'results', 'v2', 'pq_v2_clusters.csv'));
% per-phase harmonic currents of the garage feeder (A peak), cluster validation of the superposition
sp = table((1:H)', 'VariableNames', {'h'});
for c = 1:numel(cases)
    for k = 1:3, sp.(sprintf('%s_ph%d', cases{c}, k)) = S.(cases{c}).Ig(:, k); end
    sp.(sprintf('%s_In', cases{c})) = S.(cases{c}).In;
end
sp.IEEE519_lim_pct = S.A_N10.lim_individual;
writetable(sp, fullfile(root, 'results', 'v2', 'pq_v2_cluster_spectra.csv'));

%% (2) every vehicle alone (design EMF): per-charger spectra and IEC 61000-3-2
lim = iec61000_3_2_classA(40);
srows = {}; irows = {};
for cs = {'A_N10', 'B_N10', 'MIX_N10'}
    veh = read_veh(fullfile(vdir, ['veh_' cs{1} '.csv']));
    for i = 1:numel(veh.phase)
        v1 = sub_veh(veh, i);
        [M, P1] = run_single(cfg0, v1, sprintf('single_%s_%02d', cs{1}, i), mdir, i == 1);
        th = M.Ichph - (1:H)' * M.Vph1;
        for h = 1:H, srows(end+1, :) = {cs{1}, i, v1.type, v1.V, v1.E/(v1.V/2), v1.Pdc, h, M.Ich_rms_h(h), wrapToPi(th(h))}; end %#ok<AGROW>
        r = M.Ich_rms_h(2:40) ./ lim(2:40);
        [w, iw] = max(r);
        irows(end+1, :) = {cs{1}, i, v1.type, v1.V, v1.Pdc, P1, M.Ich1_rms, M.THDi_ch1, M.Ich_rms_h(3), M.Ich_rms_h(5), ...
            w, iw + 1, double(w <= 1)}; %#ok<AGROW>
    end
end
writetable(cell2table(srows, 'VariableNames', {'Case', 'k', 'type', 'V', 'Ecell', 'Pdc_W', 'h', 'Irms_A', 'theta_rad'}), ...
    fullfile(root, 'results', 'v2', 'pq_v2_single_spectra.csv'));
writetable(cell2table(irows, 'VariableNames', {'Case', 'k', 'type', 'V', 'Pdc_W', 'Pgrid_W', 'Irms_A', 'THDi_pct', ...
    'I3_A', 'I5_A', 'WorstRatio', 'WorstOrder', 'ClassA_compliant'}), fullfile(root, 'results', 'v2', 'pq_v2_iec.csv'));

%% (3) EMF sweep of charger A (60 V and 48 V reference chargers, rated 0.9 kW at the design EMF)
Es = 2.00:0.05:2.45; trows = {}; wrows = {};
for V = [60 48]
    for e = Es
        v1 = struct('phase', 1, 'V', V, 'E', V/2*e, 'Pdc', 900, 'type', 'A');
        [M, Pg] = run_single(cfg0, v1, sprintf('sweepA_%dV', V), mdir, e == 2.15);
        trows(end+1, :) = {V, e, Pg, M.Pbat_kW*1e3, M.THDi_ch1}; %#ok<AGROW>
        th = M.Ichph - (1:H)' * M.Vph1;
        for h = 1:H, wrows(end+1, :) = {'A', V, e, 900, h, M.Ich_rms_h(h), wrapToPi(th(h))}; end %#ok<AGROW>
    end
end
TT = cell2table(trows, 'VariableNames', {'V', 'Ecell_V', 'Pgrid_W', 'Pbattery_W', 'THDi_pct'});
writetable(TT, fullfile(root, 'results', 'v2', 'pq_v2_taper_both.csv'));
% taper table in the v1 format (60 V reference) used by garage_model.py
t60 = TT(TT.V == 60, :);
t60.Pgrid_rel = t60.Pgrid_W / t60.Pgrid_W(abs(t60.Ecell_V - 2.15) < 1e-9);
writetable(t60(:, {'Ecell_V', 'Pgrid_W', 'Pbattery_W', 'THDi_pct', 'Pgrid_rel'}), fullfile(root, 'results', 'v2', 'pq_taper_v2.csv'));

%% (4) charger B alone at 30-100 % of its rating (1.1 kW DC)
for f = [0.3 0.5 0.7 0.85 1.0]
    v1 = struct('phase', 1, 'V', 48, 'E', 48/2*2.15, 'Pdc', 1100*f, 'type', 'B');
    M = run_single(cfg0, v1, 'sweepB', mdir, f == 1.0);
    th = M.Ichph - (1:H)' * M.Vph1;
    for h = 1:H, wrows(end+1, :) = {'B', 48, f, 1100*f, h, M.Ich_rms_h(h), wrapToPi(th(h))}; end %#ok<AGROW>
end
writetable(cell2table(wrows, 'VariableNames', {'type', 'V', 'Ecell_or_frac', 'Pdc_W', 'h', 'Irms_A', 'theta_rad'}), ...
    fullfile(root, 'results', 'v2', 'pq_v2_sweep_spectra.csv'));
save(fullfile(root, 'results', 'v2', 'pq_v2.mat'), 'S', 'T', 'cfg0', 'J');
PQ.T = T; PQ.S = S;
end

% ----------------------------------------------------------------------------------------------
function [M, Pgrid] = run_single(cfg0, v1, name, mdir, saveIt)
cfg = cfg0; cfg.veh = v1;
if v1.type == 'B', cfg.Tstop = cfg.TstopB; else, cfg.Tstop = cfg.TstopA; end
[mdl, info] = build_charger_cluster(1, v1.type, cfg);
out = sim(mdl);
M = pq_metrics(out, cfg, info);
% fundamental phase angle of the charger's phase voltage (LV bus) for relative harmonic angles
M.Vph1 = M.Vlph1(v1.phase);
Pgrid = M.Pgarage_kW * 1e3;
if saveIt, save_system(mdl, fullfile(mdir, [name '.slx'])); end
close_system(mdl, 0);
end

function veh = read_veh(f)
t = readtable(f, 'TextType', 'char');
veh.phase = t.phase; veh.V = t.V; veh.E = t.E; veh.Pdc = t.Pdc; veh.type = char(t.type)';
end

function v1 = sub_veh(veh, i)
v1 = struct('phase', 1, 'V', veh.V(i), 'E', veh.E(i), 'Pdc', veh.Pdc(i), 'type', veh.type(i));
end
