function export_simulink_figures_v2(root)
%EXPORT_SIMULINK_FIGURES_V2  Vector figures of the v2 Simscape garage model (DPDC garage DT).
%   The model is built with build_charger_cluster and the v2 network data (run_pq_v2 settings).
%   Three chargers (one per phase: A, A, B) keep the diagram legible; the study itself uses
%   the 10 vehicles of the garage. Outputs (figures/):
%     sl2_garage.pdf     11 kV Thevenin -> Dyn11 200 kVA DT -> 4-wire LV line -> garage bus
%     sl2_chargerA.pdf   inside charger A (line-frequency transformer, diode bridge, DC side, battery)
%     sl2_chargerB.pdf   inside charger B (averaged boost-PFC model with DC-link voltage loop)
%   The same models are saved in code/simulink/models_v2/ (figure_garage3.slx etc.).
if nargin < 1, root = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
addpath(fullfile(root, 'code', 'simulink'));
J = jsondecode(fileread(fullfile(root, 'results', 'v2', 'garage_pcc.json')));
c = pq_config(J.dt_kVA*1e3);
c.Ssc = J.Ssc_hv_MVA*1e6; c.XR = J.XR_hv; c.trR = J.dt_Rpct/2/100; c.trX = J.dt_Xpct/2/100;
c.trRm = 1/(J.dt_NLL_W/(J.dt_kVA*1e3)); c.trLm = 1/(J.dt_imag_pct/100);
c.Rcable = J.lv_branch_R_ohm; c.Lcable = J.lv_branch_L_H;
c.Pbase = J.Pbase_night_kW*1e3; c.Qbase = c.Pbase*tan(acos(J.pf_base));
c.ext.EcellDesign = 2.15; c.Vsrc_pu = J.Vhv_night_pu;
outDir = fullfile(root, 'figures'); mdir = fullfile(root, 'code', 'simulink', 'models_v2');
setappdata(0, 'slAutoroute', true);
cleanup = onCleanup(@() rmappdata(0, 'slAutoroute'));
c.veh = struct('phase', [1; 2; 3], 'V', [60; 48; 48], 'E', [64.5; 51.6; 51.6], 'Pdc', [900; 900; 1100], 'type', 'AAB');
mdl = build_charger_cluster(3, 'M', c);
out(mdl, fullfile(outDir, 'sl2_garage.pdf'));
save_system(mdl, fullfile(mdir, 'figure_garage3.slx')); close_system('figure_garage3', 0);
c1 = c; c1.veh = struct('phase', 1, 'V', 60, 'E', 64.5, 'Pdc', 900, 'type', 'A');
mdl = build_charger_cluster(1, 'A', c1); isolate(mdl, '^Ch01_'); out(mdl, fullfile(outDir, 'sl2_chargerA.pdf')); close_system(mdl, 0);
c1.veh.type = 'B'; c1.veh.Pdc = 1100;
mdl = build_charger_cluster(1, 'B', c1); isolate(mdl, '^Ch01_'); out(mdl, fullfile(outDir, 'sl2_chargerB.pdf')); close_system(mdl, 0);
end

function isolate(mdl, pattern)
b = find_system(mdl, 'SearchDepth', 1, 'Type', 'Block');
names = get_param(b, 'Name');
del = b(cellfun(@isempty, regexp(names, pattern, 'once')));
for k = 1:numel(del), delete_block(del{k}); end
L = find_system(mdl, 'FindAll', 'on', 'Type', 'line');
for k = 1:numel(L)
    try
        if get_param(L(k), 'SrcBlockHandle') < 0 || any(get_param(L(k), 'DstBlockHandle') < 0)
            delete_line(L(k));
        end
    catch
    end
end
end

function out(sys, f)
print(['-s' sys], '-dpdf', f);
tmp = [tempname '.pdf'];
if system(sprintf('pdfcrop --margins 2 "%s" "%s"', f, tmp)) == 0 && isfile(tmp), movefile(tmp, f, 'f'); end
fprintf('exported %s\n', f);
end
