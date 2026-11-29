function MC = run_montecarlo(root, nMC, tag, opts, Efun)
%RUN_MONTECARLO  Monte Carlo days x cases (fixed seeds).
%   run_montecarlo(root)                 main study (results/mc_summary.csv, mc_results.mat)
%   run_montecarlo(root, [], tag, opts, Efun)
%       tag  : suffix of the output files (e.g. '_de100', '_host')
%       opts : options passed to mc_context (e.g. baseShape, itList)
%       Efun : optional function handle E = Efun(E) modifying the parameters
%   Results: results/mc_summary<tag>.csv, results/mc_results<tag>.mat,
%            results/mc_vehicle_stats<tag>.csv
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 3 || isempty(tag), tag = ''; end
if nargin < 4 || isempty(opts), opts = struct(); end
E = apply_pq_to_params(root, ev_parameters());
if nargin >= 5 && ~isempty(Efun), E = Efun(E); end
if nargin >= 2 && ~isempty(nMC), E.nMC = nMC; end
if ~isfield(opts, 'useHarm'), opts.useHarm = true; end
ctx = mc_context(root, E, opts);
nP = numel(E.pens); nTe = numel(E.techs); nS = numel(E.strats);
names = mc_metric_names(); nM = numel(names); T = E.T; nb = ctx.net.nbus;
nKr = numel(E.krGrid);
Mall = nan(nP, nTe, nS, nM, E.nMC);
sPev = zeros(nP, nTe, nS, T); sPhead = sPev; sVminT = sPev; sThH = sPev; sK = sPev;
sVheat = zeros(nTe, nS, nb, T); sVheat0 = zeros(nb, T); sVprof = zeros(nP, nTe, nS, nb);
sFbus = zeros(nP, nTe, nS, nb - 1); sFkr = zeros(nP, nTe, nS, nKr);
sPbase = zeros(1, T); sTa = zeros(1, T);
vst = nan(E.nMC, 5);
start_pool();
t0 = tic;
parfor k = 1:E.nMC
    [Mk, pk, vk] = simulate_day(ctx, k);
    Mall(:, :, :, :, k) = Mk;
    sPev = sPev + pk.Pev; sPhead = sPhead + pk.Phead; sVminT = sVminT + pk.VminT;
    sThH = sThH + pk.thHref; sK = sK + pk.Kref; sVheat = sVheat + pk.Vheat; sVheat0 = sVheat0 + pk.Vheat0;
    sVprof = sVprof + pk.Vprof; sPbase = sPbase + pk.Pbase; sTa = sTa + pk.Ta;
    sFbus = sFbus + pk.FEQAbus; sFkr = sFkr + pk.FEQAkr;
    vst(k, :) = [vk.EreqLA vk.EreqLI vk.tchLA vk.tchLI vk.day];
end
runtime = toc(t0);
n = E.nMC;
prof = struct('Pev', sPev/n, 'Phead', sPhead/n, 'VminT', sVminT/n, 'thHref', sThH/n, ...
    'Kref', sK/n, 'Vheat', sVheat/n, 'Vheat0', sVheat0/n, 'Vprof', sVprof/n, 'Pbase', sPbase/n, ...
    'Ta', sTa/n, 'FEQAbus', sFbus/n, 'FEQAkr', sFkr/n);
% ---- summary table: mean, P5, P95 for each case and metric
rows = {};
for ip = 1:nP
    for it = ctx.itList
        for is = 1:nS
            x = squeeze(Mall(ip, it, is, :, :));                 % nM x nMC
            mu = mean(x, 2, 'omitnan')'; p5 = prctile(x, 5, 2)'; p95 = prctile(x, 95, 2)';
            fe = mean(x(strcmp(names, 'FEQA_ref'), :), 'omitnan');
            feh = mean(x(strcmp(names, 'FEQA_ref_harm'), :), 'omitnan');
            if isnan(feh), feh = fe; end                         % no E3W -> no harmonics
            fworst = max(squeeze(prof.FEQAbus(ip, it, is, :)));  % annual mean, worst transformer
            rows(end+1, :) = [{100*E.pens(ip), E.techs{it}, E.strats{is}}, ...
                num2cell(mu), num2cell(p5), num2cell(p95), ...
                {fe*8760, E.tr.life_h/(fe*8760), feh*8760, E.tr.life_h/(feh*8760), ...
                 100*(feh - fe)/fe, fworst*8760}]; %#ok<AGROW>
        end
    end
end
vn = [{'Penetration_pct', 'Technology', 'Strategy'}, strcat(names, '_mean'), ...
    strcat(names, '_p5'), strcat(names, '_p95'), ...
    {'AgeingHoursPerYear_ref', 'LifeYears_ref', 'AgeingHoursPerYear_ref_harm', 'LifeYears_ref_harm', ...
     'HarmonicAgeingContribution_pct', 'AgeingHoursPerYear_worstTx_harm'}];
S = cell2table(rows, 'VariableNames', vn);
writetable(S, fullfile(root, 'results', ['mc_summary' tag '.csv']));
V = array2table(vst, 'VariableNames', {'EreqLA_kWh', 'EreqLI_kWh', 'tChargeLA_h', 'tChargeLI_h', 'dayOfYear'});
writetable(V, fullfile(root, 'results', ['mc_vehicle_stats' tag '.csv']));
info.N100 = ctx.N100; info.refBus = ctx.refBus; info.Srated = ctx.Srated;
info.runtime_s = runtime; info.nMC = E.nMC; info.opts = opts; info.itList = ctx.itList;
save(fullfile(root, 'results', ['mc_results' tag '.mat']), 'Mall', 'prof', 'names', 'E', 'info', '-v7.3');
MC.S = S; MC.Mall = Mall; MC.prof = prof; MC.info = info; MC.E = E;
fprintf('Monte Carlo%s: %d days, %.0f s\n', tag, E.nMC, runtime);
end

function start_pool()
p = gcp('nocreate');
if isempty(p)
    try
        parpool('Processes', feature('numcores'));
    catch
        warning('run_montecarlo:nopool', 'No parallel pool; running serially.');
    end
end
end
