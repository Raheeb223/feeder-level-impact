function run_superpos_r3(root)
%RUN_SUPERPOS_R3  Revision 3: check the harmonic superposition (Eq. 8) away from the design point.
%   The full Simscape garage of ten diode-bridge chargers (vehicles of veh_A_N10.csv) is solved
%     (a) with every charger at the cell EMF 2.05, 2.15, 2.30 and 2.40 V (low to high SOC),
%     (b) at the design EMF with the 11 kV source 5 % below and above its night-time voltage,
%     (c) at the design EMF with 30 % of the other customers' night load replaced by capacitor-input
%         rectifiers (background voltage distortion), the same total active power.
%   Output: results/v2/r3_superpos_cluster.csv (peak amplitude per harmonic, per phase and neutral)
%   The superposition counterpart is computed by code/superpos_r3.py from the single-charger sweeps.
if nargin < 1, root = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
addpath(fullfile(root, 'code')); addpath(fullfile(root, 'code', 'simulink'));
J = jsondecode(fileread(fullfile(root, 'results', 'v2', 'garage_pcc.json')));
cfg0 = pq_config(J.dt_kVA*1e3);
cfg0.Ssc = J.Ssc_hv_MVA*1e6;  cfg0.XR = J.XR_hv;
cfg0.trR = J.dt_Rpct/2/100;   cfg0.trX = J.dt_Xpct/2/100;
cfg0.trRm = 1/(J.dt_NLL_W/(J.dt_kVA*1e3));
cfg0.trLm = 1/(J.dt_imag_pct/100);
cfg0.Rcable = J.lv_branch_R_ohm; cfg0.Lcable = J.lv_branch_L_H;
cfg0.Pbase = J.Pbase_night_kW*1e3; cfg0.Qbase = cfg0.Pbase*tan(acos(J.pf_base));
cfg0.ext.EcellDesign = 2.15;
cfg0.Vsrc_pu = J.Vhv_night_pu;
t = readtable(fullfile(root, 'results', 'v2', 'simulink', 'veh_A_N10.csv'), 'TextType', 'char');
veh0.phase = t.phase; veh0.V = t.V; veh0.E = t.E; veh0.Pdc = t.Pdc; veh0.type = char(t.type)';
cases = {'E205', 2.05, 1.00, 0; 'E215', 2.15, 1.00, 0; 'E230', 2.30, 1.00, 0; 'E240', 2.40, 1.00, 0; ...
         'Vlo', 2.15, 0.95, 0; 'Vhi', 2.15, 1.05, 0; 'BG30', 2.15, 1.00, 0.30};
H = 50; rows = {};
for c = 1:size(cases, 1)
    cfg = cfg0; veh = veh0;
    veh.E = cases{c, 2} * veh.V / 2;                     % V/2 cells of 2 V nominal
    cfg.veh = veh; cfg.Tstop = cfg.TstopA;
    cfg.Vsrc_pu = cfg0.Vsrc_pu * cases{c, 3};
    if cases{c, 4} > 0
        cfg.ext.bgNL = cases{c, 4} * cfg0.Pbase; cfg.Pbase = (1 - cases{c, 4}) * cfg0.Pbase;
        cfg.Qbase = cfg.Pbase * tan(acos(J.pf_base));
    end
    t0 = tic;
    [mdl, info] = build_charger_cluster(numel(veh.phase), 'A', cfg);
    out = sim(mdl); M = pq_metrics(out, cfg, info); close_system(mdl, 0);
    for h = 1:H
        rows(end+1, :) = {cases{c, 1}, cases{c, 2}, cases{c, 3}, cases{c, 4}, h, M.Ig(h, 1), M.Ig(h, 2), M.Ig(h, 3), ...
            M.In(h), M.Pgarage_kW, M.THDv}; %#ok<AGROW>
    end
    fprintf('%s P=%.2f kW THDv=%.2f %% (%.0f s)\n', cases{c, 1}, M.Pgarage_kW, M.THDv, toc(t0));
end
T = cell2table(rows, 'VariableNames', {'case', 'Ecell', 'Vrel', 'bg', 'h', 'ph1', 'ph2', 'ph3', 'In', 'Pgarage_kW', 'THDv'});
writetable(T, fullfile(root, 'results', 'v2', 'r3_superpos_cluster.csv'));
end
