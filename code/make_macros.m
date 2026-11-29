function make_macros(root)
%MAKE_MACROS  Write results/numbers.tex (copied to paper/numbers.tex).
%   Every result number quoted in the paper is a \newcommand produced here, so
%   no result is hard-typed in main.tex (checked by code/check_numbers.py).
%   Percentage changes are computed from the values rounded as displayed, so
%   that a reader can reproduce them from the tables.
%   Transformer ageing macros include the IEEE C57.110 harmonic losses
%   (AgeingNoH* = sinusoidal currents only).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
rd = fullfile(root, 'results');
S  = readtable(fullfile(rd, 'mc_summary.csv'), 'TextType', 'char');
V  = readtable(fullfile(rd, 'validation.csv'), 'TextType', 'char');
PQ = readtable(fullfile(rd, 'pq_summary.csv'), 'TextType', 'char');
SA = readtable(fullfile(rd, 'sensitivity.csv'), 'TextType', 'char');
VS = readtable(fullfile(rd, 'mc_vehicle_stats.csv'));
R  = load(fullfile(rd, 'mc_results.mat'), 'info', 'E');
B  = load(fullfile(root, 'data', 'base_profiles.mat'), 'info');
E = R.E; info = R.info;
L = {};
    function add(name, val, fmt)
        if nargin < 3, fmt = '%.2f'; end
        if ischar(val), s = val; else, s = sprintf(fmt, val); end
        L{end+1} = sprintf('\\newcommand{\\%s}{%s}', name, s);
    end
    function v = g(pen, tech, strat, col)
        r = S.Penetration_pct == pen & strcmp(S.Technology, tech) & strcmp(S.Strategy, strat);
        v = S.(col)(r);
    end
SN = {'One','Two','Three','Four'}; TN = {'LA','MIX','LI'}; TL = {'LA','Mix','LI'};

%% validation / data
add('ValLoss', V.This_model(1), '%.2f'); add('ValLossRef', V.Reference(1), '%.2f');
add('ValLossErr', V.Error_percent(1), '%.3f'); add('ValVmin', V.This_model(2), '%.4f');
add('ValVminRef', V.Reference(2), '%.4f'); add('ValVminErr', V.Error_percent(2), '%.3f');
add('PGCBPeak', B.info.peakMW, '%.0f'); add('PGCBLF', B.info.loadFactor, '%.2f');
add('PGCBOutliers', B.info.nOutliersReplaced, '%d'); add('PGCBMissing', B.info.nMissingHoursFilled, '%d');
add('TambMax', B.info.TambMax, '%.1f'); add('TambMin', B.info.TambMin, '%.1f'); add('TambMean', B.info.TambMean, '%.1f');
add('RhoHundred', E.rho100, '%.3f'); add('NHundred', sum(info.N100), '%d');
add('RefBus', info.refBus, '%d'); add('NRef', info.N100(info.refBus), '%d');
add('StrRef', info.Srated(info.refBus), '%.0f'); add('NMC', info.nMC, '%d');
add('MCRuntime', info.runtime_s/60, '%.1f');
add('EreqLA', mean(VS.EreqLA_kWh), '%.2f'); add('EreqLI', mean(VS.EreqLI_kWh), '%.2f');
add('TchLA', mean(VS.tChargeLA_h), '%.1f'); add('TchLI', mean(VS.tChargeLI_h), '%.1f');
add('EnergySavingLI', 100*(1 - mean(VS.EreqLI_kWh)/mean(VS.EreqLA_kWh)), '%.0f');
add('WindowMean', E.dep(1) - E.arr(1), '%.1f');   % mean plug-in window (difference of assumed means)
add('EtaChLA', E.etaCh_LA, '%.3f'); add('EtaChLI', E.etaCh_LI, '%.3f');
add('DPFLA', E.DPF_LA, '%.3f'); add('DPFLI', E.DPF_LI, '%.3f');

%% base case and per-strategy metrics at 100 % penetration
add('BaseVmin', g(0,'LA','S1','Vmin_pu_mean'), '%.4f'); add('BaseVminPfive', g(0,'LA','S1','Vmin_pu_p5'), '%.4f');
add('BaseTbelow', g(0,'LA','S1','pctTimeBelow095_mean'), '%.1f');
add('BasePeak', g(0,'LA','S1','Ppeak_kW_mean')/1e3, '%.3f');
add('BaseLoss', g(0,'LA','S1','Eloss_kWh_mean'), '%.0f');
add('BaseLF', g(0,'LA','S1','LoadFactor_mean'), '%.3f');
add('BaseAgeing', g(0,'LA','S1','AgeingHoursPerYear_ref'), '%.0f');
add('BaseLife', g(0,'LA','S1','LifeYears_ref'), '%.0f');
add('BaseThetaH', g(0,'LA','S1','thetaHmax_ref_C_mean'), '%.1f');
for it = 1:3
    for is = 1:4
        sfx = [SN{is} TL{it}];
        add(['Vmin' sfx], g(100,TN{it},['S' num2str(is)],'Vmin_pu_mean'), '%.4f');
        add(['VminPfive' sfx], g(100,TN{it},['S' num2str(is)],'Vmin_pu_p5'), '%.4f');
        add(['Tbelow' sfx], g(100,TN{it},['S' num2str(is)],'pctTimeBelow095_mean'), '%.1f');
        add(['Peak' sfx], g(100,TN{it},['S' num2str(is)],'Ppeak_kW_mean')/1e3, '%.3f');
        add(['PeakPninefive' sfx], g(100,TN{it},['S' num2str(is)],'Ppeak_kW_p95')/1e3, '%.3f');
        add(['Loss' sfx], g(100,TN{it},['S' num2str(is)],'Eloss_kWh_mean'), '%.0f');
        add(['LF' sfx], g(100,TN{it},['S' num2str(is)],'LoadFactor_mean'), '%.3f');
        add(['Unserved' sfx], g(100,TN{it},['S' num2str(is)],'pctUnserved_mean'), '%.1f');
        add(['UnservedPninefive' sfx], g(100,TN{it},['S' num2str(is)],'pctUnserved_p95'), '%.1f');
        add(['Ageing' sfx], g(100,TN{it},['S' num2str(is)],'AgeingHoursPerYear_ref_harm'), '%.0f');
        add(['AgeingNoH' sfx], g(100,TN{it},['S' num2str(is)],'AgeingHoursPerYear_ref'), '%.0f');
        add(['AgeingPninefive' sfx], 8760*g(100,TN{it},['S' num2str(is)],'FEQA_ref_harm_p95'), '%.0f');   % ageing rate on the P95 day (h/yr)
        add(['HarmContrib' sfx], g(100,TN{it},['S' num2str(is)],'HarmonicAgeingContribution_pct'), '%.1f');
        add(['Life' sfx], g(100,TN{it},['S' num2str(is)],'LifeYears_ref_harm'), '%.0f');
        add(['AgeingWorst' sfx], g(100,TN{it},['S' num2str(is)],'AgeingHoursPerYear_worstTx_harm'), '%.0f');
        add(['DVmax' sfx], 100*g(100,TN{it},['S' num2str(is)],'dVmax_pu_mean'), '%.2f');
        add(['DVmaxPninefive' sfx], 100*g(100,TN{it},['S' num2str(is)],'dVmax_pu_p95'), '%.2f');
        add(['DVminDay' sfx], 100*g(100,TN{it},['S' num2str(is)],'dVminDay_pu_mean'), '%.2f');
        add(['TDDref' sfx], g(100,TN{it},['S' num2str(is)],'TDD95_ref_pct_mean'), '%.1f');
        add(['VminPninetyfive' sfx], g(100,TN{it},['S' num2str(is)],'Vmin_pu_p95'), '%.4f');
        add(['LossPfive' sfx], g(100,TN{it},['S' num2str(is)],'Eloss_kWh_p5'), '%.0f');
        add(['LossPninefive' sfx], g(100,TN{it},['S' num2str(is)],'Eloss_kWh_p95'), '%.0f');
        add(['PeakPfive' sfx], g(100,TN{it},['S' num2str(is)],'Ppeak_kW_p5')/1e3, '%.3f');
        add(['ThetaH' sfx], g(100,TN{it},['S' num2str(is)],'thetaHmax_ref_C_mean'), '%.1f');
        add(['PevPeak' sfx], g(100,TN{it},['S' num2str(is)],'PevPeak_kW_mean'), '%.0f');
        add(['NAct' sfx], g(100,TN{it},['S' num2str(is)],'nActiveMax_ref_mean'), '%.0f');
    end
end
% derived comparisons (lead-acid, 100 %)
r3 = @(x) round(x/1e3, 3);                     % MW as displayed
pb = r3(g(0,'LA','S1','Ppeak_kW_mean')); p1 = r3(g(100,'LA','S1','Ppeak_kW_mean')); p4 = r3(g(100,'LA','S4','Ppeak_kW_mean'));
add('PeakIncOneLA', 100*(p1/pb - 1), '%.1f');
add('PeakIncFourLA', 100*(p4/pb - 1), '%.1f');
add('PeakCutFourLA', 100*(p1 - p4)/(p1 - pb), '%.0f');
lb = round(g(0,'LA','S1','Eloss_kWh_mean')); l1 = round(g(100,'LA','S1','Eloss_kWh_mean'));
add('LossIncOneLA', 100*(l1/lb - 1), '%.1f');
ab = round(g(0,'LA','S1','AgeingHoursPerYear_ref')); a1 = round(g(100,'LA','S1','AgeingHoursPerYear_ref_harm'));
a4 = round(g(100,'LA','S4','AgeingHoursPerYear_ref_harm')); a4i = round(g(100,'LI','S4','AgeingHoursPerYear_ref_harm'));
add('AgeingIncOneLA', 100*(a1/ab - 1), '%.0f'); add('AgeingIncFourLA', 100*(a4/ab - 1), '%.0f');
add('AgeingIncFourLI', 100*(a4i/ab - 1), '%.0f');
add('HarmAgeingIncOneLA', g(100,'LA','S1','HarmonicAgeingContribution_pct'), '%.1f');
add('HarmAgeingIncOneLI', g(100,'LI','S1','HarmonicAgeingContribution_pct'), '%.2f');
add('PeakIncOneLI', 100*(r3(g(100,'LI','S1','Ppeak_kW_mean'))/pb - 1), '%.1f');
add('PeakIncTwoLA', 100*(r3(g(100,'LA','S2','Ppeak_kW_mean'))/pb - 1), '%.1f');
add('PeakIncThreeLA', 100*(r3(g(100,'LA','S3','Ppeak_kW_mean'))/pb - 1), '%.1f');
add('BaseLifeYears', E.tr.life_h/ab, '%.0f');
% penetration sweep, uncontrolled lead-acid
for p = [10 25 50 75]
    nm = {'Ten','TwentyFive','Fifty','SeventyFive'}; nm = nm{[10 25 50 75] == p};
    add(['PeakOneLAp' nm], g(p,'LA','S1','Ppeak_kW_mean')/1e3, '%.3f');
    add(['LossOneLAp' nm], g(p,'LA','S1','Eloss_kWh_mean'), '%.0f');
    add(['AgeingOneLAp' nm], g(p,'LA','S1','AgeingHoursPerYear_ref_harm'), '%.0f');
end

%% Simulink PQ study
Nmax = max(PQ.N);
for ty = 'AB'
    for N = unique(PQ.N)'
        r = strcmp(PQ.Charger, ty) & PQ.N == N;
        nn = num2words(N);
        add(['THDi' ty nn], PQ.THDi_pct(r), '%.1f');
        add(['PF' ty nn], PQ.PF(r), '%.3f');
        add(['DPF' ty nn], PQ.DPF(r), '%.3f');
        add(['THDv' ty nn], PQ.THDv_pct(r), '%.2f');
        add(['InRatio' ty nn], PQ.In_over_Iphase(r), '%.2f');
        add(['Ithree' ty nn], PQ.I3_pct(r), '%.1f');
        add(['Ifive' ty nn], PQ.I5_pct(r), '%.1f');
        add(['Iseven' ty nn], PQ.I7_pct(r), '%.1f');
        add(['IscIL' ty nn], PQ.Isc_over_IL(r), '%.0f');
        add(['TDDlim' ty nn], PQ.TDD_limit_pct(r), '%.0f');
        add(['NViol' ty nn], PQ.N_individual_violations(r), '%d');
        add(['Eta' ty nn], PQ.Efficiency(r), '%.3f');
        add(['Pgrid' ty nn], PQ.Pgrid_kW(r), '%.1f');
        add(['THDiTr' ty nn], PQ.THDi_transformer_pct(r), '%.1f');
        add(['THDiSingle' ty nn], PQ.THDi_single_charger_pct(r), '%.1f');
    end
end
add('NmaxPQ', Nmax, '%d');
add('THDiArangeLo', min(PQ.THDi_pct(strcmp(PQ.Charger,'A'))), '%.1f');
add('THDiArangeHi', max(PQ.THDi_pct(strcmp(PQ.Charger,'A'))), '%.1f');

%% sensitivity
b1 = SA(strcmp(SA.Parameter,'Base') & strcmp(SA.Strategy,'S1'), :);
add('SensBaseAgeing', b1.AgeingHoursPerYear_ref_harm, '%.0f'); add('SensBaseVmin', b1.Vmin_mean_pu, '%.4f');
pars = unique(SA.Parameter(~strcmp(SA.Parameter,'Base')), 'stable');
rngA = zeros(numel(pars),1); rngV = rngA;
for k = 1:numel(pars)
    rr = SA(strcmp(SA.Parameter, pars{k}) & strcmp(SA.Strategy,'S1'), :);
    rngA(k) = max([rr.AgeingHoursPerYear_ref_harm; b1.AgeingHoursPerYear_ref_harm]) - min([rr.AgeingHoursPerYear_ref_harm; b1.AgeingHoursPerYear_ref_harm]);
    rngV(k) = max([rr.Vmin_mean_pu; b1.Vmin_mean_pu]) - min([rr.Vmin_mean_pu; b1.Vmin_mean_pu]);
end
[~, ia] = max(rngA); [~, iv] = max(rngV);
add('SensTopAgeing', lower(pars{ia}), '%s'); add('SensTopVmin', lower(pars{iv}), '%s');
sv = @(p, lev, col) SA.(col)(strcmp(SA.Parameter,p) & strcmp(SA.Level,lev) & strcmp(SA.Strategy,'S1'));
add('SensAgeingHot', sv('Ambient temperature','May (hot)','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingCool', sv('Ambient temperature','Jan (cool)','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingSmallTr', sv('Transformer rating','x0.8','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingLargeTr', sv('Transformer rating','x1.25','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingPhigh', sv('Charger power','+30%','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingPlow', sv('Charger power','-30%','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingLate', sv('Plug-in time','+1 h','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingEarly', sv('Plug-in time','-1 h','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingLI', sv('Li-ion share','100%','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensAgeingDense', sv('Fleet density (household demand)','x1.25 (0.8 kW/hh)','AgeingHoursPerYear_ref_harm'), '%.0f');
add('SensVminDense', sv('Fleet density (household demand)','x1.25 (0.8 kW/hh)','Vmin_mean_pu'), '%.4f');
add('SensUnservedPlow', sv('Charger power','-30%','Eunserved_mean_kWh'), '%.0f');
add('SensUnservedPhigh', sv('Charger power','+30%','Eunserved_mean_kWh'), '%.0f');
add('SensUnservedBase', b1.Eunserved_mean_kWh, '%.0f');
b4 = SA(strcmp(SA.Parameter,'Base') & strcmp(SA.Strategy,'S4'), :);
add('SensBaseAgeingFour', b4.AgeingHoursPerYear_ref_harm, '%.0f');
sv4 = @(p, lev, col) SA.(col)(strcmp(SA.Parameter,p) & strcmp(SA.Level,lev) & strcmp(SA.Strategy,'S4'));
add('SensAgeingSmallTrFour', sv4('Transformer rating','x0.8','AgeingHoursPerYear_ref_harm'), '%.0f');

revision_macros(root, @add);
revision_macros_p1(root, @add);   % revision R1, step P1 (P1.1-P1.8) and P2.1 search counts
revision_macros_p2(root, @add);   % revision R2: plausibility checks of assumed parameters
revision_macros_p3(root, @add);   % revision R2: E3W road test (analyse_field_test.m)
revision_macros_p4(root, @add);   % revision R2: run sizes, harmonic break-even, sweep of f

%% assumptions table rows (from assumptions.csv) -> \AssumptionRows
ao = detectImportOptions(fullfile(root, 'assumptions.csv'), 'Delimiter', ',');
ao = setvartype(ao, 'char');                 % keep values such as "6.0e6" as text
A = readtable(fullfile(root, 'assumptions.csv'), ao);
rowsTex = cell(height(A), 1);
for k = 1:height(A)
    rowsTex{k} = sprintf('%s & %s & %s & %s & %s \\\\', texesc(A.Parameter{k}), ...
        texesc(A.Value{k}), texesc(A.Unit{k}), texesc(A.Type{k}), texesc(A.Source_or_justification{k}));
end
L{end+1} = ['\newcommand{\AssumptionRows}{' strjoin(rowsTex, ' ') '}'];

fid = fopen(fullfile(root, 'results', 'numbers.tex'), 'w');
fprintf(fid, '%% numbers.tex -- AUTO-GENERATED by code/make_macros.m from results/*.csv.\n');
fprintf(fid, '%% Do not edit by hand; re-run run_all.m.\n');
fprintf(fid, '%s\n', L{:});
fclose(fid);
copyfile(fullfile(root, 'results', 'numbers.tex'), fullfile(root, 'paper', 'numbers.tex'));
fprintf('make_macros: %d macros written\n', numel(L));
end

function s = texesc(s)
if isnumeric(s), s = num2str(s); end
s = strrep(s, '\', '\textbackslash{}');
s = strrep(s, '%', '\%'); s = strrep(s, '&', '\&'); s = strrep(s, '_', '\_');
s = strrep(s, '#', '\#'); s = strrep(s, '~', '\textasciitilde{}');
s = strrep(s, '+/-', '$\pm$');
% typeset units and symbols of the plain-text register
s = regexprep(s, '(?<![A-Za-z])ohm(?![A-Za-z])', '$\\Omega$');
s = regexprep(s, '(?<![A-Za-z])uF(?![A-Za-z])', '$\\mu$F'); s = regexprep(s, '(?<![A-Za-z])uH(?![A-Za-z])', '$\\mu$H');
s = regexprep(s, '(?<![A-Za-z])degC(?![A-Za-z])', '$^\\circ$C'); s = regexprep(s, '(?<=\d) C(?=[ -]|$)', '\\,$^\\circ$C');
s = regexprep(s, '(?<![A-Za-z])eta(?![A-Za-z])', '$\\eta$'); s = strrep(s, 'mm2', 'mm$^2$');
s = regexprep(s, '(?<=\S) x (?=\S)', ' $\\times$ '); s = strrep(s, '->', '$\to$');
sub = {'L\_dc','$L_{dc}$'; 'R\_int','$R_{int}$'; 'V\_f','$V_f$'; 'R\_on','$R_{on}$'; 'C\_dc','$C_{dc}$'; ...
    'V\_ref','$V_{ref}$'; 'R\_s','$R_s$'; 'L\_s','$L_s$'; 'V\_dc','$V_{dc}$'; 'N\_BD','$N_{BD}$'; 'H\_BD','$H_{BD}$'; 'V\_0','$V_0$'};
for k = 1:size(sub, 1), s = strrep(s, sub{k, 1}, sub{k, 2}); end
s = strrep(s, ',', ',\allowbreak{}');        % let long distribution strings wrap
% bib keys in the source column become citations
keys = {'CPD2025','BBS2022census','BBS2023','Divya2009','BERC2026','PGCB2025uci','PGCB2025', ...
    'NASAPOWER','Gelaro2017','Baran1989','IEEEC57110','IEEEC5791','Singh2003', ...
    'BaranWu1989','Zimmerman2011','Barnwal2026','Saltelli2010','IEEE519','IEC61000\\_3\\_2'};
cite = {'CPD2025','BBS2023','BBS2023','Divya2009','BERC2026','PGCB2025','PGCB2025', ...
    'NASAPOWER','Gelaro2017','Baran1989','IEEEC57110','IEEEC5791','Singh2003', ...
    'BaranWu1989','Zimmerman2011','Barnwal2026','Saltelli2010','IEEE519','IEC61000_3_2'};
for k = 1:numel(keys)
    s = regexprep(s, ['(?<![A-Za-z{])' keys{k} '(?![A-Za-z0-9])'], ['\\cite{' cite{k} '}']);
end
s = regexprep(s, ';?\s*TODO-AUTHOR[^;]*', '');   % TODO notes stay in assumptions.csv / TODO_AUTHOR.md
end

function w = num2words(n)
m = containers.Map({5, 10, 20, 40, 60}, {'Five', 'Ten', 'Twenty', 'Forty', 'Sixty'});
w = m(n);
end
