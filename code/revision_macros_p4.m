function revision_macros_p4(root, add)
%REVISION_MACROS_P4  Macros of revision R2, step 3 (called by make_macros):
%   run sizes, break-even harmonic scaling (analyse_hosting.m: HarmScaleCrit) and the
%   sweep of the de-embedded share f (run_scenarios.m: _de25, _de50, _de75, _de100).
%   Writes results/deembed_sweep.csv.
rd = fullfile(root, 'results');
E = ev_parameters();
r3 = @(x) round(x/1e3, 3);

%% run sizes
add('SensNMC', E.sens.nMC, '%d');
nSim = 72 * E.nMC;                                   % 6 densities x 3 technologies x 4 strategies
add('NSimDays', sprintf('%d\\,%03d', floor(nSim/1000), mod(nSim, 1000)));

%% break-even scaling of the harmonic currents (lead-acid, S1)
PQ = readtable(fullfile(rd, 'pq_summary.csv'), 'TextType', 'char');
thd = PQ.THDi_pct(strcmp(PQ.Charger, 'A'));
HF = readtable(fullfile(rd, 'hosting_feeder.csv'), 'TextType', 'char');
sF = HF.HarmScaleCrit(strcmp(HF.Technology, 'LA') & strcmp(HF.Strategy, 'S1'));
sFall = HF.HarmScaleCrit(strcmp(HF.Technology, 'LA'));
add('HarmCritFeeder', 100*sF, '%.0f');               % % of the modelled harmonic currents
add('HarmCritFeederMax', 100*max(sFall), '%.0f');    % largest over S1-S4
add('HarmCritTHDLo', sF*min(thd), '%.0f'); add('HarmCritTHDHi', sF*max(thd), '%.0f');
HG = readtable(fullfile(rd, 'hosting_garage.csv'), 'TextType', 'char');
q = HG(HG.S_kVA == 250 & strcmp(HG.Technology, 'LA') & strcmp(HG.Strategy, 'S1'), :);
add('HarmCritGarLo', 100*min(q.HarmScaleCrit), '%.0f');
add('HarmCritGarHi', 100*max(q.HarmScaleCrit), '%.0f');
qa = HG(strcmp(HG.Technology, 'LA'), :);
add('HarmCritGarMax', 100*max(qa.HarmScaleCrit), '%.0f');   % all ratings, preloads, strategies

%% sweep of the de-embedded share f (lead-acid, additional fleet at 100 %)
DE = load(fullfile(root, 'data', 'base_profiles_deembedded.mat')); DE = DE.DE;
fr = [0 DE.sweepFrac];
tags = [{''}, arrayfun(@(f) sprintf('_de%d', round(100*f)), DE.sweepFrac, 'UniformOutput', false)];
lbl = {'Zero', 'TwentyFive', 'Fifty', 'SeventyFive', 'Hundred'};
assert(numel(fr) == numel(lbl) && all(abs(fr - (0:0.25:1)) < 1e-9), 'unexpected sweep of f');
resid = [1 DE.sweepMinResidual];
n = numel(fr); T = table(100*fr(:), 'VariableNames', {'f_pct'});
v = nan(n, 10);
for k = 1:n
    S = readtable(fullfile(rd, ['mc_summary' tags{k} '.csv']), 'TextType', 'char');
    g = @(pen, st, col) S.(col)(S.Penetration_pct == pen & strcmp(S.Technology, 'LA') & strcmp(S.Strategy, st));
    pb = r3(g(0, 'S1', 'Ppeak_kW_mean'));
    p = arrayfun(@(is) r3(g(100, sprintf('S%d', is), 'Ppeak_kW_mean')), 1:4);
    ab = round(g(0, 'S1', 'AgeingHoursPerYear_ref_harm'));
    a1 = round(g(100, 'S1', 'AgeingHoursPerYear_ref_harm'));
    a4 = round(g(100, 'S4', 'AgeingHoursPerYear_ref_harm'));
    [~, best] = min(p);
    v(k, :) = [100*resid(k), pb, 100*(p(1)/pb - 1), 100*(p(4)/pb - 1), 100*(p(1) - p(4))/(p(1) - pb), ...
        ab, a1, a4, 100*(a1/ab - 1), best];
    add(['DeSwResid' lbl{k}], v(k,1), '%.0f');
    add(['DeSwBasePeak' lbl{k}], v(k,2), '%.3f');
    add(['DeSwPeakIncOne' lbl{k}], v(k,3), '%.1f');
    add(['DeSwPeakIncFour' lbl{k}], v(k,4), '%.1f');
    add(['DeSwAgeBase' lbl{k}], v(k,6), '%.0f');
    add(['DeSwAgeOne' lbl{k}], v(k,7), '%.0f');
    add(['DeSwAgeFour' lbl{k}], v(k,8), '%.0f');
    add(['DeSwAgeIncOne' lbl{k}], v(k,9), '%.0f');
end
T = [T array2table(v, 'VariableNames', {'MinNightResidual_pct', 'BasePeak_MW', 'PeakIncS1_pct', ...
    'PeakIncS4_pct', 'PeakCutS4_pct', 'AgeingBase_h', 'AgeingS1_h', 'AgeingS4_h', 'AgeingIncS1_pct', 'LowestPeakStrategy'})];
writetable(T, fullfile(rd, 'deembed_sweep.csv'));
add('DeSwPeakIncOneMin', min(v(:,3)), '%.1f'); add('DeSwPeakIncOneMax', max(v(:,3)), '%.1f');
add('DeSwAgeIncOneMin', min(v(:,9)), '%.0f'); add('DeSwAgeIncOneMax', max(v(:,9)), '%.0f');
end
