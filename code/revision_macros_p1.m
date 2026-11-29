function revision_macros_p1(root, add)
%REVISION_MACROS_P1  Macros for revision R1, step P1 (P1.1-P1.8) and the P2.1 search.
%   add(name, value, fmt) appends one \newcommand (called by make_macros).
%   Percentage changes are computed from values rounded as displayed.
rd = fullfile(root, 'results');
E = apply_pq_to_params(root, ev_parameters());
r3 = @(x) round(x/1e3, 3);
rdx = @(f) readtable(fullfile(rd, f), 'TextType', 'char');
    function v = gs(S, pen, tech, strat, col)
        v = S.(col)(S.Penetration_pct == pen & strcmp(S.Technology, tech) & strcmp(S.Strategy, strat));
    end
S0 = rdx('mc_summary.csv');

%% P1.1 substation voltage, LV drop at the reference garage ----------------------------
nmV = {'Vthree', 'Vfive'}; tg = {'_v103', '_v105'};
for k = 1:2
    S = rdx(['mc_summary' tg{k} '.csv']);
    add(['Vsub' nmV{k}], E.VsubList(k + 1), '%.2f');
    add(['BaseVmin' nmV{k}], gs(S, 0, 'LA', 'S1', 'Vmin_pu_mean'), '%.4f');
    add(['VminOneLA' nmV{k}], gs(S, 100, 'LA', 'S1', 'Vmin_pu_mean'), '%.4f');
    add(['DVmaxOneLA' nmV{k}], 100*gs(S, 100, 'LA', 'S1', 'dVmax_pu_mean'), '%.2f');
    add(['DVmaxOneLI' nmV{k}], 100*gs(S, 100, 'LI', 'S1', 'dVmax_pu_mean'), '%.2f');
    add(['BaseAgeing' nmV{k}], gs(S, 0, 'LA', 'S1', 'AgeingHoursPerYear_ref'), '%.0f');
    add(['AgeingOneLA' nmV{k}], gs(S, 100, 'LA', 'S1', 'AgeingHoursPerYear_ref_harm'), '%.0f');
    add(['BaseTbelow' nmV{k}], gs(S, 0, 'LA', 'S1', 'pctTimeBelow095_mean'), '%.1f');
    add(['TbelowOneLA' nmV{k}], gs(S, 100, 'LA', 'S1', 'pctTimeBelow095_mean'), '%.1f');
    robust_row(S, nmV{k});
end
    function robust_row(S, nm)
        % peak and ageing changes (lead-acid, alpha = 100 %) for the robustness table
        pb_ = r3(gs(S, 0, 'LA', 'S1', 'Ppeak_kW_mean')); ab_ = round(gs(S, 0, 'LA', 'S1', 'AgeingHoursPerYear_ref'));
        add(['RbVmin' nm], gs(S, 0, 'LA', 'S1', 'Vmin_pu_mean'), '%.3f');
        add(['RbDV' nm], 100*gs(S, 100, 'LA', 'S1', 'dVmax_pu_mean'), '%.2f');
        add(['RbPeakOne' nm], 100*(r3(gs(S, 100, 'LA', 'S1', 'Ppeak_kW_mean'))/pb_ - 1), '%.1f');
        add(['RbPeakFour' nm], 100*(r3(gs(S, 100, 'LA', 'S4', 'Ppeak_kW_mean'))/pb_ - 1), '%.1f');
        add(['RbAgeBase' nm], ab_, '%.0f');
        add(['RbAgeOne' nm], round(gs(S, 100, 'LA', 'S1', 'AgeingHoursPerYear_ref_harm')), '%.0f');
        add(['RbAgeFour' nm], round(gs(S, 100, 'LA', 'S4', 'AgeingHoursPerYear_ref_harm')), '%.0f');
        add(['RbAgeIncOne' nm], 100*(round(gs(S, 100, 'LA', 'S1', 'AgeingHoursPerYear_ref_harm'))/ab_ - 1), '%.0f');
    end
robust_row(S0, 'Main');
robust_row(rdx('mc_summary_res.csv'), 'Res');
robust_row(rdx('mc_summary_f69.csv'), 'SN');
add('LVlenM', 1e3*E.lv.len_km, '%.0f');
if ~ismember('VminLV_ref_pu_mean', S0.Properties.VariableNames)    % main run older than P1
    warning('revision_macros_p1:lv', 'mc_summary.csv has no LV metrics; using the 1.03 pu run');
end
add('LVBaseVmin', gs(S0, 0, 'LA', 'S1', 'VminLV_ref_pu_mean'), '%.3f');
for tt = {'LA', 'LI'}
    for st = {'S1', 'S4'}
        sfx = [strrep(strrep(st{1}, 'S1', 'One'), 'S4', 'Four') tt{1}];
        add(['LVVmin' sfx], gs(S0, 100, tt{1}, st{1}, 'VminLV_ref_pu_mean'), '%.3f');
        add(['LVdV' sfx], 100*gs(S0, 100, tt{1}, st{1}, 'dVLVmax_ref_pu_mean'), '%.1f');
        add(['LVdVPninefive' sfx], 100*gs(S0, 100, tt{1}, st{1}, 'dVLVmax_ref_pu_p95'), '%.1f');
    end
end

%% P1.2 IEEE 69-bus ------------------------------------------------------------------
V69 = rdx('validation69.csv');
add('ValSNLoss', V69.This_model(1), '%.2f'); add('ValSNLossRef', V69.Reference(1), '%.2f');
add('ValSNLossErr', V69.Error_percent(1), '%.3f');
add('ValSNVmin', V69.This_model(2), '%.4f'); add('ValSNVminRef', V69.Reference(2), '%.4f');
add('ValSNVminErr', V69.Error_percent(2), '%.3f'); add('ValSNVminBus', V69.This_model(3), '%d');
add('ValSNP', V69.This_model(4), '%.1f'); add('ValSNQ', V69.This_model(5), '%.1f');
S = rdx('mc_summary_f69.csv');
I69 = load(fullfile(rd, 'mc_results_f69.mat'), 'info'); I69 = I69.info;
add('RefBusSN', I69.refBus, '%d'); add('NRefSN', I69.N100(I69.refBus), '%d');
add('NHundredSN', sum(I69.N100), '%d'); add('StrRefSN', I69.Srated(I69.refBus), '%.0f');
pb = r3(gs(S, 0, 'LA', 'S1', 'Ppeak_kW_mean'));
add('BaseVminSN', gs(S, 0, 'LA', 'S1', 'Vmin_pu_mean'), '%.4f');
add('BasePeakSN', pb, '%.3f');
ab = round(gs(S, 0, 'LA', 'S1', 'AgeingHoursPerYear_ref'));
add('BaseAgeingSN', ab, '%.0f');
lb = round(gs(S, 0, 'LA', 'S1', 'Eloss_kWh_mean')); add('BaseLossSN', lb, '%.0f');
SNn = {'One', 'Two', 'Three', 'Four'};
for tt = {'LA', 'LI'}
    for is = 1:4
        sfx = [SNn{is} tt{1} 'SN']; st = sprintf('S%d', is);
        add(['Vmin' sfx], gs(S, 100, tt{1}, st, 'Vmin_pu_mean'), '%.4f');
        add(['DVmax' sfx], 100*gs(S, 100, tt{1}, st, 'dVmax_pu_mean'), '%.2f');
        add(['Peak' sfx], gs(S, 100, tt{1}, st, 'Ppeak_kW_mean')/1e3, '%.3f');
        add(['PeakInc' sfx], 100*(r3(gs(S, 100, tt{1}, st, 'Ppeak_kW_mean'))/pb - 1), '%.1f');
        add(['Loss' sfx], gs(S, 100, tt{1}, st, 'Eloss_kWh_mean'), '%.0f');
        add(['LossInc' sfx], 100*(round(gs(S, 100, tt{1}, st, 'Eloss_kWh_mean'))/lb - 1), '%.1f');
        add(['Unserved' sfx], gs(S, 100, tt{1}, st, 'pctUnserved_mean'), '%.1f');
        add(['Ageing' sfx], gs(S, 100, tt{1}, st, 'AgeingHoursPerYear_ref_harm'), '%.0f');
        add(['AgeingWorst' sfx], gs(S, 100, tt{1}, st, 'AgeingHoursPerYear_worstTx_harm'), '%.0f');
    end
end
add('AgeingIncOneLASN', 100*(round(gs(S, 100, 'LA', 'S1', 'AgeingHoursPerYear_ref_harm'))/ab - 1), '%.0f');

%% P1.3 residential base-load shape ----------------------------------------------------
RSf = load(fullfile(root, 'data', 'base_profiles_residential.mat')); RS = RSf.RS;
add('ResSInd', 100*RS.sInd, '%.0f'); add('ResLF', RS.loadFactor, '%.2f');
add('ResPeakHour', sprintf('%02d:00', RS.peakHour));
S = rdx('mc_summary_res.csv');
pb = r3(gs(S, 0, 'LA', 'S1', 'Ppeak_kW_mean')); ab = round(gs(S, 0, 'LA', 'S1', 'AgeingHoursPerYear_ref'));
add('BasePeakRes', pb, '%.3f'); add('BaseAgeingRes', ab, '%.0f');
add('BaseVminRes', gs(S, 0, 'LA', 'S1', 'Vmin_pu_mean'), '%.4f');
for tt = {'LA', 'LI'}
    for is = [1 4]
        sfx = [SNn{is} tt{1} 'Res']; st = sprintf('S%d', is);
        add(['PeakInc' sfx], 100*(r3(gs(S, 100, tt{1}, st, 'Ppeak_kW_mean'))/pb - 1), '%.1f');
        a = round(gs(S, 100, tt{1}, st, 'AgeingHoursPerYear_ref_harm'));
        add(['Ageing' sfx], a, '%.0f'); add(['AgeingInc' sfx], 100*(a/ab - 1), '%.0f');
        add(['DVmax' sfx], 100*gs(S, 100, tt{1}, st, 'dVmax_pu_mean'), '%.2f');
    end
end
% the same quantities for the national shape (for the comparison sentence)
ab0 = round(gs(S0, 0, 'LA', 'S1', 'AgeingHoursPerYear_ref'));
add('AgeingIncOneLINat', 100*(round(gs(S0, 100, 'LI', 'S1', 'AgeingHoursPerYear_ref_harm'))/ab0 - 1), '%.0f');

%% P1.4 strategies S1-S5 and LP accuracy -----------------------------------------------
f = fullfile(rd, 'mc_summary_strat.csv');
if isfile(f)
    S = rdx('mc_summary_strat.csv');
    stN = {'S1', 'One'; 'S2', 'Two'; 'S2b', 'TwoB'; 'S3', 'Three'; 'S4', 'Four'; 'S4FE', 'FourFE'; 'S5', 'Five'};
    pb = r3(gs(S, 0, 'LA', 'S1', 'Ppeak_kW_mean')); ab = round(gs(S, 0, 'LA', 'S1', 'AgeingHoursPerYear_ref'));
    for tt = {'LA', 'LI'}
        for k = 1:size(stN, 1)
            sfx = ['St' stN{k, 2} tt{1}]; st = stN{k, 1};
            add(['Peak' sfx], gs(S, 100, tt{1}, st, 'Ppeak_kW_mean')/1e3, '%.3f');
            add(['PeakInc' sfx], 100*(r3(gs(S, 100, tt{1}, st, 'Ppeak_kW_mean'))/pb - 1), '%.1f');
            add(['Unserved' sfx], gs(S, 100, tt{1}, st, 'pctUnserved_mean'), '%.1f');
            add(['Ageing' sfx], gs(S, 100, tt{1}, st, 'AgeingHoursPerYear_ref_harm'), '%.0f');
            add(['AgeingWorst' sfx], gs(S, 100, tt{1}, st, 'AgeingHoursPerYear_worstTx_harm'), '%.0f');
            add(['DVmax' sfx], 100*gs(S, 100, tt{1}, st, 'dVmax_pu_mean'), '%.2f');
            add(['Loss' sfx], gs(S, 100, tt{1}, st, 'Eloss_kWh_mean'), '%.0f');
        end
    end
    add('BaseAgeingWorst', gs(S, 0, 'LA', 'S1', 'AgeingHoursPerYear_worstTx_harm'), '%.0f');
end
add('SBmarginH', E.S2b.margin_h, '%.1f'); add('DepErrH', E.depErr_h, '%.1f');
add('EnergyErrPct', 100*E.S4FE.energyErr, '%.0f'); add('BaseErrPct', 100*E.S4FE.baseErr, '%.0f');
add('FEmarginH', E.S4FE.margin_h, '%.1f');
LQ = rdx('lp_vs_qp.csv');
add('LPQPDays', height(LQ), '%d');
add('LPQPGapMean', mean(LQ.ObjectiveGap_pct), '%.3f'); add('LPQPGapMax', max(LQ.ObjectiveGap_pct), '%.3f');
add('LPQPPeakMean', mean(LQ.PeakDiff_kW), '%.0f'); add('LPQPPeakMax', max(abs(LQ.PeakDiff_kW)), '%.0f');
add('LPQPPeakMaxPct', 100*max(abs(LQ.PeakDiff_kW))/gs(S0, 100, 'LA', 'S4', 'Ppeak_kW_mean'), '%.1f');
add('LPQPUnservedMax', max(abs(LQ.UnservedDiff_kWh)), '%.3f');
add('LPTime', mean(LQ.TimeLP_s), '%.2f'); add('QPTime', mean(LQ.TimeQP_s), '%.1f');

%% P1.5 lead-acid charging taper -------------------------------------------------------
f = fullfile(rd, 'pq_taper.csv');
if isfile(f)
    TP = rdx('pq_taper.csv');
    gat = @(e) interp1(TP.Ecell_V, TP.Pgrid_rel, e);
    cfg = pq_config(); add('TaperEdesign', cfg.EcellDesign, '%.2f');
    add('TaperRelLow', 100*gat(E.taper.ePts(1)), '%.0f');
    add('TaperRelMid', 100*gat(E.taper.ePts(2)), '%.0f');
    add('TaperRelHigh', 100*gat(E.taper.ePts(3)), '%.0f');
    add('TaperEOne', E.taper.ePts(1), '%.2f'); add('TaperETwo', E.taper.ePts(2), '%.2f');
    add('TaperEThree', E.taper.ePts(3), '%.2f'); add('TaperSocKnee', 100*E.taper.socPts(2), '%.0f');
end
f = fullfile(rd, 'mc_summary_taper.csv');
if isfile(f)
    S = rdx('mc_summary_taper.csv');
    pb = r3(gs(S, 0, 'LA', 'S1', 'Ppeak_kW_mean'));
    for is = 1:4
        st = sprintf('S%d', is); sfx = [SNn{is} 'LATaper'];
        add(['Peak' sfx], gs(S, 100, 'LA', st, 'Ppeak_kW_mean')/1e3, '%.3f');
        add(['PeakInc' sfx], 100*(r3(gs(S, 100, 'LA', st, 'Ppeak_kW_mean'))/pb - 1), '%.1f');
        add(['Unserved' sfx], gs(S, 100, 'LA', st, 'pctUnserved_mean'), '%.1f');
        add(['Ageing' sfx], gs(S, 100, 'LA', st, 'AgeingHoursPerYear_ref_harm'), '%.0f');
    end
    p1 = r3(gs(S, 100, 'LA', 'S1', 'Ppeak_kW_mean')); p4 = r3(gs(S, 100, 'LA', 'S4', 'Ppeak_kW_mean'));
    add('PeakCutFourLATaper', 100*(p1 - p4)/(p1 - pb), '%.0f');
    VT = rdx('mc_vehicle_stats_taper.csv');
    add('TchLATaper', mean(VT.tChargeLA_h), '%.1f');
end

%% P1.6 statistics -----------------------------------------------------------------------
CV = rdx('convergence.csv');
cvh = @(st, m, n) CV.HalfWidth_pct_of_final(strcmp(CV.Strategy, st) & strcmp(CV.Metric, m) & CV.nDays == n);
nMax = max(CV.nDays);
add('ConvPeakHW', cvh('S1', 'Ppeak_kW', nMax), '%.1f');
add('ConvLossHW', cvh('S1', 'Eloss_kWh', nMax), '%.1f');
add('ConvAgeingHW', cvh('S1', 'FEQA_ref_harm', nMax), '%.1f');
add('ConvAgeingHWHundred', cvh('S1', 'FEQA_ref_harm', 100), '%.0f');
add('ConvPeakHWHundred', cvh('S1', 'Ppeak_kW', 100), '%.1f');
PD = rdx('paired_differences.csv');
pd = @(tech, cmp, m) PD(strcmp(PD.Technology, tech) & strcmp(PD.Comparison, cmp) & strcmp(PD.Metric, m), :);
x = pd('LA', 'S4-S1', 'Ppeak_kW');
add('PairPeakFourLA', -x.MeanDiff, '%.0f'); add('PairPeakFourLAlo', -x.CI_high, '%.0f');
add('PairPeakFourLAhi', -x.CI_low, '%.0f');
add('PairPeakFourLAUlo', -x.Unpaired_CI_high, '%.0f'); add('PairPeakFourLAUhi', -x.Unpaired_CI_low, '%.0f');
x = pd('LA', 'S4-S1', 'FEQA_ref_harm');
add('PairAgeFourLA', -x.MeanDiff, '%.0f'); add('PairAgeFourLAlo', -x.CI_high, '%.0f');
add('PairAgeFourLAhi', -x.CI_low, '%.0f');
add('PairAgeFourLAUlo', -x.Unpaired_CI_high, '%.0f'); add('PairAgeFourLAUhi', -x.Unpaired_CI_low, '%.0f');
x = pd('LI', 'S4-S1', 'Ppeak_kW');
add('PairPeakFourLI', -x.MeanDiff, '%.0f'); add('PairPeakFourLIlo', -x.CI_high, '%.0f'); add('PairPeakFourLIhi', -x.CI_low, '%.0f');
x = pd('LA', 'S3-S1', 'Ppeak_kW');
add('PairPeakThreeLA', x.MeanDiff, '%.1f'); add('PairPeakThreeLAlo', x.CI_low, '%.1f');
add('PairPeakThreeLAhi', x.CI_high, '%.1f');
add('PairPeakThreeLAUlo', x.Unpaired_CI_low, '%.0f'); add('PairPeakThreeLAUhi', x.Unpaired_CI_high, '%.0f');
x = pd('LA', 'S2-S1', 'Ppeak_kW');
add('PairPeakTwoLA', -x.MeanDiff, '%.0f'); add('PairPeakTwoLAshare', 100*(1 - x.ShareDaysPositive), '%.0f');
f = fullfile(rd, 'paired_differences_strat.csv');
if isfile(f)
    P2 = rdx('paired_differences_strat.csv');
    pd2 = @(tech, cmp, m) P2(strcmp(P2.Technology, tech) & strcmp(P2.Comparison, cmp) & strcmp(P2.Metric, m), :);
    for c = {'S2b', 'TwoB'; 'S4FE', 'FourFE'; 'S5', 'Five'}'
        for tt = {'LA', 'LI'}
            x = pd2(tt{1}, [c{1} '-S1'], 'Ppeak_kW');
            add(['PairPeak' c{2} tt{1}], -x.MeanDiff, '%.0f');
            add(['PairPeak' c{2} tt{1} 'lo'], -x.CI_high, '%.0f'); add(['PairPeak' c{2} tt{1} 'hi'], -x.CI_low, '%.0f');
            x = pd2(tt{1}, [c{1} '-S1'], 'pctUnserved');
            add(['PairUns' c{2} tt{1}], x.MeanDiff, '%.1f');
            add(['PairUns' c{2} tt{1} 'lo'], x.CI_low, '%.1f'); add(['PairUns' c{2} tt{1} 'hi'], x.CI_high, '%.1f');
        end
    end
end
f = fullfile(rd, 'sobol.csv');
if isfile(f)
    SB = rdx('sobol.csv'); SI = load(fullfile(rd, 'sobol.mat'), 'info'); SI = SI.info;
    add('SobolN', SI.N, '%d'); add('SobolK', SI.k, '%d'); add('SobolDays', SI.nDays, '%d');
    add('SobolEval', SI.nEval, '%d'); add('SobolRuntime', SI.runtime_s/60, '%.0f');
    % list of the input ranges for the text
    P = E.sobol.par; txt = cell(1, size(P, 1));
    for j = 1:size(P, 1)
        nmj = regexprep(lower_first(P{j, 1}), '\s*\((h|-|kW|K|pu)\)$', '');
        un = regexp(P{j, 1}, '\(([^)]*)\)$', 'tokens', 'once');
        if isempty(un) || strcmp(un{1}, '-'), u = ''; else, u = ['\,' un{1}]; end
        if P{j, 2} == -P{j, 3}, txt{j} = sprintf('%s $\\pm$%g%s', nmj, P{j, 3}, u);
        else, txt{j} = sprintf('%s %g--%g%s', nmj, P{j, 2}, P{j, 3}, u); end
    end
    add('SobolRanges', strjoin(txt, '; '));
    outs = {'Ageing_h', 'Ageing'; 'Peak_kW', 'Peak'; 'Vmin_pu', 'Vmin'; 'Unserved_pct', 'Uns'};
    ord = {'First', 'Second', 'Third'};
    for o = 1:size(outs, 1)
        T = SB(strcmp(SB.Output, outs{o, 1}), :);
        [~, ix] = sort(T.ST, 'descend');
        for j = 1:3
            add(['Sobol' outs{o, 2} ord{j} 'Name'], regexprep(lower_first(T.Parameter{ix(j)}), '\s*\([^)]*\)$', ''));
            add(['Sobol' outs{o, 2} ord{j} 'ST'], T.ST(ix(j)), '%.2f');
            add(['Sobol' outs{o, 2} ord{j} 'S'], T.S1(ix(j)), '%.2f');
        end
        add(['Sobol' outs{o, 2} 'SumS'], sum(T.S1), '%.2f');
    end
end

%% P1.7 harmonics ------------------------------------------------------------------------
f = fullfile(rd, 'pq_iec.csv');
if isfile(f)
    IE = rdx('pq_iec.csv');
    nmC = {'A 60 V', 'ASixty'; 'A 48 V', 'AFortyEight'; 'B (PFC)', 'B'};
    for k = 1:3
        T = IE(strcmp(IE.Charger, nmC{k, 1}), :);
        add(['IEC' nmC{k, 2} 'PgridLo'], min(T.Pgrid_W), '%.0f'); add(['IEC' nmC{k, 2} 'PgridHi'], max(T.Pgrid_W), '%.0f');
        add(['IEC' nmC{k, 2} 'ThreeLo'], min(T.I3_A), '%.2f'); add(['IEC' nmC{k, 2} 'ThreeHi'], max(T.I3_A), '%.2f');
        add(['IEC' nmC{k, 2} 'RatioLo'], min(T.WorstRatio), '%.2f'); add(['IEC' nmC{k, 2} 'RatioHi'], max(T.WorstRatio), '%.2f');
        add(['IEC' nmC{k, 2} 'THDLo'], min(T.THDi_pct), '%.0f'); add(['IEC' nmC{k, 2} 'THDHi'], max(T.THDi_pct), '%.0f');
        add(['IEC' nmC{k, 2} 'NPass'], sum(T.ClassA_compliant), '%d'); add(['IEC' nmC{k, 2} 'N'], height(T), '%d');
        add(['IEC' nmC{k, 2} 'Vterm'], mean(T.Vterm_V), '%.0f');
        [~, im] = max(T.Pgrid_W);
        add(['IEC' nmC{k, 2} 'IThreePct'], 100*T.I3_A(im)/T.Irms_A(im)*sqrt(1 + (T.THDi_pct(im)/100)^2), '%.0f');   % I3 / I1 at the highest rating
        % input power at which the worst harmonic reaches the Class A limit (linear interpolation)
        T = sortrows(T, 'Pgrid_W');
        j = find(T.WorstRatio(1:end-1) < 1 & T.WorstRatio(2:end) >= 1, 1);
        if isempty(j), pc = NaN;
        else, pc = interp1(T.WorstRatio(j:j+1), T.Pgrid_W(j:j+1), 1); end
        if ~isnan(pc), add(['IEC' nmC{k, 2} 'Pcross'], pc/1e3, '%.2f'); end
    end
    PQS = rdx('pq_summary.csv'); qa = strcmp(PQS.Charger, 'A');
    add('PQAPgridPerCharger', mean(PQS.Pgrid_kW(qa) ./ PQS.N(qa)), '%.2f');
    add('PQAPbatPerCharger', mean(PQS.Pbattery_kW(qa) ./ PQS.N(qa)), '%.2f');
    add('MCAPgridMean', mean(E.Pdc_LA) / E.etaCh_LA, '%.2f');
    add('IECLimThree', IE.Lim3_A(1), '%.2f'); add('IECLimFive', IE.Lim5_A(1), '%.2f');
    G48 = rdx('pq_iec_garage48.csv');
    add('GarFEN', G48.N, '%d'); add('GarFETDD', G48.TDD_pct, '%.0f'); add('GarFETDDlim', G48.TDD_limit_pct, '%.0f');
    add('GarFEIThree', G48.I3_pct_of_IL, '%.0f'); add('GarFEIThreeLim', G48.I3_limit_pct, '%.0f');
end
DV = rdx('pq_diversity.csv');
dv = @(v, n, c) DV.(c)(strcmp(DV.Variant, v) & DV.N == n);
nmD = {'identical', 'Ident'; 'diverse', 'Div'; 'diverse + 30 % SMPS', 'Mix'};
for k = 1:3
    for n = unique(DV.N)'
        nw = num2words(n);
        add(['THD' nmD{k, 2} nw], dv(nmD{k, 1}, n, 'THDi_pct'), '%.0f');
        add(['IThree' nmD{k, 2} nw], dv(nmD{k, 1}, n, 'I3_pct'), '%.0f');
        add(['PF' nmD{k, 2} nw], dv(nmD{k, 1}, n, 'PF'), '%.2f');
        add(['THDtr' nmD{k, 2} nw], dv(nmD{k, 1}, n, 'THDi_transformer_pct'), '%.1f');
    end
end
add('MixShare', 30, '%.0f');
f = fullfile(rd, 'pq_background.csv');
if isfile(f)
    BG = rdx('pq_background.csv');
    nmB = {'Lo', 'Hi'};
    for k = 1:min(2, height(BG))
        add(['BGShare' nmB{k}], BG.NonlinearShare_pct(k), '%.0f');
        add(['BGTHDbg' nmB{k}], BG.THDi_tr_bgOnly_pct(k), '%.1f');
        add(['BGTHDch' nmB{k}], BG.THDi_tr_chargersOnly_pct(k), '%.1f');
        add(['BGTHDboth' nmB{k}], BG.THDi_tr_both_pct(k), '%.1f');
        add(['BGAddThree' nmB{k}], BG.AddRatio_h3(k), '%.2f');
        add(['BGAddFive' nmB{k}], BG.AddRatio_h5(k), '%.2f');
        add(['BGAddSeven' nmB{k}], BG.AddRatio_h7(k), '%.2f');
        add(['BGTHDv' nmB{k}], BG.THDv_both_pct(k), '%.1f');
    end
end

%% P1.8 thermal-model verification --------------------------------------------------------
TV = rdx('thermal_verification.csv');
add('ThermRatedHS', TV.Model(1), '%.1f'); add('ThermRatedFAA', TV.Model(2), '%.3f');
add('ThermStep', TV.Model(3), '%.4f'); add('ThermStepRef', TV.Expected(3), '%.4f');
add('ThermODEmax', sci(TV.AbsDifference(4))); add('ThermFEQA', TV.Model(5), '%.4f');
add('ThermFEQAode', TV.Expected(5), '%.4f');

%% P2.1 literature search counts ----------------------------------------------------------
LC = rdx('lit_counts.csv');
add('LitQueries', LC.queries, '%d'); add('LitIdentified', LC.identified, '%d');
add('LitUnique', LC.unique, '%d'); add('LitTitlePass', LC.title_pass, '%d');
add('LitAbstracts', LC.abstracts_read, '%d'); add('LitNew', LC.included_new, '%d');
add('LitOther', LC.other_sources, '%d');
end

function s = lower_first(s)
% parameter names in running text: lower-case first letter unless an acronym
if numel(s) > 1 && ~isstrprop(s(2), 'upper') && ~startsWith(s, 'Li-ion'), s(1) = lower(s(1)); end
end

function s = sci(x)
% LaTeX scientific notation, one significant digit
e = floor(log10(abs(x))); m = round(x / 10^e);
s = sprintf('$%d\\times10^{%d}$', m, e);
end

function w = num2words(n)
W = containers.Map({5, 10, 20, 40, 60}, {'Five', 'Ten', 'Twenty', 'Forty', 'Sixty'});
w = W(n);
end
