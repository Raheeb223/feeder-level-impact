function SB = run_sobol(root, Nbase, nDays)
%RUN_SOBOL  Variance-based global sensitivity analysis (P1.6).
%   Sobol first-order (S_i) and total (S_Ti) indices with Saltelli sampling
%   (Saltelli et al. 2010): matrices A, B (N x k, scrambled Sobol sequence) and
%   A_B^(i); estimators S_i = mean(f_B (f_ABi - f_A))/V and S_Ti = mean((f_A -
%   f_ABi)^2)/(2V). Each model evaluation is the mean over nDays Monte Carlo days
%   (the same days for every evaluation, common random numbers) of an additional
%   lead-acid fleet at alpha = 100 % with uncontrolled charging (S1).
%   95 % confidence intervals by bootstrap over the N rows.
%   Inputs (uniform ranges, see E.sobol in ev_parameters.m).
%   Output: results/sobol.csv, results/sobol.mat
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
E0 = apply_pq_to_params(root, ev_parameters());
if nargin < 2 || isempty(Nbase), Nbase = E0.sobol.N; end
if nargin < 3 || isempty(nDays), nDays = E0.sobol.nDays; end
P = E0.sobol.par;                         % {name, lo, hi}
k = size(P, 1);
rs0 = RandStream.getGlobalStream; RandStream.setGlobalStream(RandStream('mt19937ar', 'Seed', E0.seed + 4242));
ss = scramble(sobolset(2*k), 'MatousekAffineOwen');
RandStream.setGlobalStream(rs0);
U = net(ss, Nbase);
A = U(:, 1:k); Bm = U(:, k+1:end);
X = zeros(Nbase*(k + 2), k);
X(1:Nbase, :) = A; X(Nbase+1:2*Nbase, :) = Bm;
for i = 1:k
    ABi = A; ABi(:, i) = Bm(:, i);
    X((i+1)*Nbase + (1:Nbase), :) = ABi;
end
lo = cell2mat(P(:, 2))'; hi = cell2mat(P(:, 3))';
Xs = lo + X .* (hi - lo);
nE = size(Xs, 1);
outNames = {'Ageing_h', 'Vmin_pu', 'Peak_kW', 'Unserved_pct'};
Y = nan(nE, numel(outNames));
t0 = tic;
parfor e = 1:nE
    Y(e, :) = sobol_eval(root, E0, P(:, 1), Xs(e, :), nDays);
end
runtime = toc(t0);
fA = Y(1:Nbase, :); fB = Y(Nbase+1:2*Nbase, :);
rows = {}; rsb = RandStream('mt19937ar', 'Seed', E0.seed + 4243); Bb = 1000;
for o = 1:numel(outNames)
    V = var([fA(:, o); fB(:, o)]);
    for i = 1:k
        fABi = Y((i+1)*Nbase + (1:Nbase), o);
        Si = mean(fB(:, o) .* (fABi - fA(:, o))) / V;
        STi = mean((fA(:, o) - fABi).^2) / (2*V);
        bS = zeros(Bb, 1); bT = bS;
        for b = 1:Bb
            j = randi(rsb, Nbase, Nbase, 1);
            Vb = var([fA(j, o); fB(j, o)]);
            bS(b) = mean(fB(j, o) .* (fABi(j) - fA(j, o))) / Vb;
            bT(b) = mean((fA(j, o) - fABi(j)).^2) / (2*Vb);
        end
        rows(end+1, :) = {outNames{o}, P{i, 1}, Si, prctile(bS, 2.5), prctile(bS, 97.5), ...
            STi, prctile(bT, 2.5), prctile(bT, 97.5)}; %#ok<AGROW>
    end
end
SBt = cell2table(rows, 'VariableNames', {'Output', 'Parameter', 'S1', 'S1_low', 'S1_high', 'ST', 'ST_low', 'ST_high'});
writetable(SBt, fullfile(root, 'results', 'sobol.csv'));
info = struct('N', Nbase, 'k', k, 'nDays', nDays, 'nEval', nE, 'runtime_s', runtime);
save(fullfile(root, 'results', 'sobol.mat'), 'SBt', 'Y', 'Xs', 'P', 'info', 'outNames');
SB.table = SBt; SB.info = info;
fprintf('Sobol: %d evaluations x %d days in %.0f s\n', nE, nDays, runtime);
end

function y = sobol_eval(root, E0, names, x, nDays)
E = E0; opts = struct('useHarm', true, 'ipList', find(E0.pens == 1), 'itList', 1, 'isList', 1);
for j = 1:numel(names)
    v = x(j);
    switch names{j}
        case 'Plug-in time shift (h)',    opts.arrShift = v;
        case 'Plug-out time shift (h)',   opts.depShift = v;
        case 'Mean daily DoD (-)',         E.DoD(1) = v;
        case 'Charger power scale (-)',    opts.Pscale = v;
        case 'Lead-acid charge efficiency', E.etaBat_LA = v;
        case 'Household demand (kW)',      opts.PhhPeak_kW = v;
        case 'Transformer rating ratio',   opts.kTR = v;
        case 'Ambient offset (K)',         opts.tempOffset = v;
        case 'Li-ion share (-)',           E.liShare(1) = v;
        case 'Substation voltage (pu)',    opts.Vsub = v;
        otherwise, error('run_sobol:par', 'unknown parameter %s', names{j});
    end
end
ctx = mc_context(root, E, opts);
nm = mc_metric_names(); ip = opts.ipList;
acc = zeros(nDays, 4);
for d = 1:nDays
    M = simulate_day(ctx, d);
    m = squeeze(M(ip, 1, 1, :));
    acc(d, :) = [m(strcmp(nm, 'FEQA_ref_harm'))*8760, m(strcmp(nm, 'Vmin_pu')), ...
        m(strcmp(nm, 'Ppeak_kW')), m(strcmp(nm, 'pctUnserved'))];
end
y = mean(acc, 1);
end
