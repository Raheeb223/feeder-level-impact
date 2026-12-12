function X = run_pq_extensions(root, Str, parts)
%RUN_PQ_EXTENSIONS  Additional Simscape studies (extensions of the charger models).
%   (1) IEC 61000-3-2: one charger at a time on the stiff garage supply at the normal
%       operating point (terminal voltage close to nominal), charger A with 48 V and
%       60 V packs and charger B over their rating ranges; harmonic currents in A rms
%       compared with the Class A limits.
%   (2) Charger diversity: charger-A clusters with randomised leakage impedance and
%       DC inductance, and with a share of non-PFC switch-mode (type C) chargers.
%   (3) Background distortion: part of the linear base load replaced by capacitor-
%       input rectifiers; transformer harmonic currents with and without chargers.
%   (4) EMF sweep of one charger A (design EMF fixed) -> grid power versus battery
%       EMF, used for the lead-acid charging taper (results/pq_taper.csv).
%   (1b) Garage of chargers that comply individually: N chargers A with 48 V packs
%       only (Class A compliant at every simulated rating), IEEE 519 at the garage.
%   parts (optional): subset of {'iec','iecgar','div','bg','taper'} (default: all); results of
%   parts not run are kept from results/pq_extensions.mat.
%   Outputs: results/pq_iec.csv, pq_diversity.csv, pq_background.csv, pq_taper.csv,
%            results/pq_extensions.mat
if nargin < 1, root = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
if nargin < 2 || isempty(Str), Str = []; end
if nargin < 3 || isempty(parts), parts = {'iec', 'iecgar', 'div', 'bg', 'taper'}; end
xf = fullfile(root, 'results', 'pq_extensions.mat');
c0 = pq_config(Str);
c0.Tstop = c0.TstopA;
X = struct();
if numel(parts) < 5 && isfile(xf), L = load(xf); X = L.X; end

%% (1) IEC 61000-3-2 single-charger test ------------------------------------------
if ismember('iec', parts)
lim = iec61000_3_2_classA(40);
cases = {'A', 1.0, 'A 60 V'; 'A', 0.0, 'A 48 V'; 'B', 1.0, 'B (PFC)'};
rows = {};
for k = 1:size(cases, 1)
    ty = cases{k, 1};
    if ty == 'A', plist = c0.iecPdcA; else, plist = c0.iecPdcB; end
    for Pdc = plist
        c = c0; c.share60V = cases{k, 2};
        if ty == 'A', c.chA.PdcMin = Pdc; c.chA.PdcMax = Pdc; c.Tstop = c0.TstopA;
        else, c.chB.PdcMin = Pdc; c.chB.PdcMax = Pdc; c.Tstop = c0.TstopB; end
        [mdl, info] = build_charger_cluster(1, ty, c);
        out = sim(mdl); close_system(mdl, 0);
        M = pq_metrics(out, c, info);
        Ih = M.Ich_rms_h(1:40);
        ratio = Ih(2:40) ./ lim(2:40);
        [worst, iw] = max(ratio);
        Vt = mean(M.Vl(1, :))/sqrt(2);
        rows(end+1, :) = {cases{k, 3}, Pdc, M.Pgarage_kW*1e3, Vt, M.Ich1_rms, M.THDi_ch1, M.PF, Ih(3), Ih(5), ...
            Ih(7), Ih(9), lim(3), lim(5), lim(7), lim(9), worst, iw + 1, worst <= 1}; %#ok<AGROW>
        X.iec.(matlab.lang.makeValidName(sprintf('%s_%d', cases{k, 3}, Pdc))) = struct('Ih', Ih, 'lim', lim);
        fprintf('IEC %-8s Pdc=%4.0f W Pgrid=%4.0f W V=%.1f V I=%.2f A THDi=%.1f%% I3=%.2f A (lim %.2f) worst %.2f (h%d)\n', ...
            cases{k, 3}, Pdc, M.Pgarage_kW*1e3, Vt, M.Ich1_rms, M.THDi_ch1, Ih(3), lim(3), worst, iw + 1);
    end
end
T = cell2table(rows, 'VariableNames', {'Charger', 'Pdc_W', 'Pgrid_W', 'Vterm_V', 'Irms_A', 'THDi_pct', 'PF', 'I3_A', ...
    'I5_A', 'I7_A', 'I9_A', 'Lim3_A', 'Lim5_A', 'Lim7_A', 'Lim9_A', 'WorstRatio', 'WorstOrder', 'ClassA_compliant'});
writetable(T, fullfile(root, 'results', 'pq_iec.csv'));
X.iecTable = T;
end

%% (1b) garage of individually compliant chargers -------------------------------------
if ismember('iecgar', parts)
c = c0; c.share60V = 0.0; N = max(c0.Nlist);
[mdl, info] = build_charger_cluster(N, 'A', c);
out = sim(mdl); close_system(mdl, 0);
M = pq_metrics(out, c, info);
T = table(N, M.THDi, M.TDD, M.lim_TDD, M.Ih_pct_of_IL(3), M.lim_individual(3), M.IscIL, M.n_violating_h, ...
    'VariableNames', {'N', 'THDi_pct', 'TDD_pct', 'TDD_limit_pct', 'I3_pct_of_IL', 'I3_limit_pct', 'IscIL', 'N_violating_orders'});
writetable(T, fullfile(root, 'results', 'pq_iec_garage48.csv'));
X.iecGarage = T;
fprintf('IEC-compliant garage (48 V, N=%d): TDD %.1f %% (limit %.1f %%), I3 %.1f %% of IL (limit %.1f %%)\n', ...
    N, M.TDD, M.lim_TDD, M.Ih_pct_of_IL(3), M.lim_individual(3));
end

%% (2) charger diversity and mixed fleets ---------------------------------------------
if ismember('div', parts)
rows = {};
variants = {'identical', struct(); 'diverse', struct('divA', true); ...
            'diverse + 30 % SMPS', struct('divA', true, 'mixC', c0.mixCshare)};
for v = 1:size(variants, 1)
    for N = c0.NlistExt
        c = c0; c.ext = variants{v, 2};
        [mdl, info] = build_charger_cluster(N, 'A', c);
        out = sim(mdl); close_system(mdl, 0);
        M = pq_metrics(out, c, info);
        rows(end+1, :) = {variants{v, 1}, N, M.THDi, M.Ih_pct(3), M.Ih_pct(5), M.Ih_pct(7), M.PF, ...
            M.In_over_Iph, M.TDD, M.lim_TDD, M.THDi_tr}; %#ok<AGROW>
        fprintf('DIV %-20s N=%2d THDi=%.1f%% I3=%.1f%% PF=%.3f\n', variants{v, 1}, N, M.THDi, M.Ih_pct(3), M.PF);
    end
end
T = cell2table(rows, 'VariableNames', {'Variant', 'N', 'THDi_pct', 'I3_pct', 'I5_pct', 'I7_pct', 'PF', ...
    'In_over_Iphase', 'TDD_pct', 'TDD_limit_pct', 'THDi_transformer_pct'});
writetable(T, fullfile(root, 'results', 'pq_diversity.csv'));
X.divTable = T;
end

%% (3) background distortion -----------------------------------------------------------
if ismember('bg', parts)
rows = {}; Nb = max(c0.Nlist);
for share = c0.bgShares
    It = struct();
    for run = {'bg', 'ch', 'both'}
        c = c0;
        if ~strcmp(run{1}, 'ch') && share > 0
            c.ext.bgNL = share*c0.Pbase;
            c.Pbase = (1 - share)*c0.Pbase;           % same total active base load
        end
        Nrun = Nb; if strcmp(run{1}, 'bg'), Nrun = 0; end
        if strcmp(run{1}, 'bg') && share == 0, continue; end
        [mdl, info] = build_charger_cluster(Nrun, 'A', c);
        out = sim(mdl); close_system(mdl, 0);
        M = pq_metrics(out, c, info);
        It.(run{1}) = M;
    end
    if share == 0, continue; end
    hs = [3 5 7];
    canc = zeros(1, 3);
    for j = 1:3
        h = hs(j);
        canc(j) = mean(It.both.It(h, :)) / (mean(It.bg.It(h, :)) + mean(It.ch.It(h, :)));
    end
    rows(end+1, :) = {100*share, It.bg.THDi_tr, It.ch.THDi_tr, It.both.THDi_tr, ...
        mean(It.bg.It(3,:))/sqrt(2), mean(It.ch.It(3,:))/sqrt(2), mean(It.both.It(3,:))/sqrt(2), ...
        canc(1), canc(2), canc(3), It.both.THDv}; %#ok<AGROW>
    fprintf('BG share %.0f%%: THDi_tr bg %.1f%% ch %.1f%% both %.1f%%; I3 ratio %.2f, I5 %.2f, I7 %.2f\n', ...
        100*share, It.bg.THDi_tr, It.ch.THDi_tr, It.both.THDi_tr, canc);
end
T = cell2table(rows, 'VariableNames', {'NonlinearShare_pct', 'THDi_tr_bgOnly_pct', 'THDi_tr_chargersOnly_pct', ...
    'THDi_tr_both_pct', 'I3_tr_bg_A', 'I3_tr_ch_A', 'I3_tr_both_A', 'AddRatio_h3', 'AddRatio_h5', ...
    'AddRatio_h7', 'THDv_both_pct'});
writetable(T, fullfile(root, 'results', 'pq_background.csv'));
X.bgTable = T;
end

%% (4) EMF sweep of one charger A (lead-acid charging taper) ----------------------------
if ismember('taper', parts)
rows = {};
for e = c0.EcellSweep
    c = c0; c.share60V = 1.0;
    c.EcellMin = e; c.EcellMax = e;
    c.ext.EcellDesign = c0.EcellDesign;
    c.chA.PdcMin = c0.chA.PdcMax; c.Tstop = c0.TstopA;
    [mdl, info] = build_charger_cluster(1, 'A', c);
    out = sim(mdl); close_system(mdl, 0);
    M = pq_metrics(out, c, info);
    rows(end+1, :) = {e, M.Pgarage_kW*1e3, M.Pbat_kW*1e3, M.THDi_ch1}; %#ok<AGROW>
    fprintf('EMF %.2f V/cell: Pgrid %.0f W, Pbat %.0f W\n', e, M.Pgarage_kW*1e3, M.Pbat_kW*1e3);
end
T = cell2table(rows, 'VariableNames', {'Ecell_V', 'Pgrid_W', 'Pbattery_W', 'THDi_pct'});
pn = interp1(T.Ecell_V, T.Pgrid_W, c0.EcellDesign);
T.Pgrid_rel = T.Pgrid_W / pn;
writetable(T, fullfile(root, 'results', 'pq_taper.csv'));
X.taperTable = T;
end
save(fullfile(root, 'results', 'pq_extensions.mat'), 'X');
end
