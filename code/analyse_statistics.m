function ST = analyse_statistics(root)
%ANALYSE_STATISTICS  Monte Carlo convergence and paired strategy comparisons (P1.6).
%   (1) Convergence: running mean and 95 % bootstrap confidence interval of key
%       metrics versus the number of simulated days (lead-acid, alpha = 100 %).
%   (2) Paired differences: because all strategies use the same random days
%       (common random numbers), strategy effects are evaluated day by day as
%       paired differences d_k = x_k(S) - x_k(S1); the mean and its 95 % bootstrap
%       percentile interval are reported (B resamples of days, fixed seed).
%   Outputs: results/convergence.csv, results/paired_differences.csv,
%            results/paired_differences_strat.csv (if mc_results_strat.mat exists),
%            results/statistics.mat
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
R = load(fullfile(root, 'results', 'mc_results.mat'), 'Mall', 'names', 'E');
nm = R.names; E = R.E; ip = find(E.pens == 1);
B = 2000; rs = RandStream('mt19937ar', 'Seed', E.seed + 31337);
col = @(n) strcmp(nm, n);
mets = {'Ppeak_kW', 'Peak (kW)', 1; 'Eloss_kWh', 'Loss (kWh/day)', 1; ...
        'FEQA_ref_harm', 'Ageing (h/yr)', 8760; 'Vmin_pu', 'Vmin (pu)', 1; ...
        'pctUnserved', 'Unserved (%)', 1; 'dVmax_pu', 'dVmax (pu)', 1};
% ---------------- (1) convergence ------------------------------------------------
nList = [10 20 50 100 200 300 500 700 1000 2000 3000 4000]; nList = nList(nList <= size(R.Mall, 5));
rows = {};
for is = [1 4]
    for m = 1:size(mets, 1)
        x = squeeze(R.Mall(ip, 1, is, col(mets{m,1}), :)) * mets{m,3};
        for n = nList
            xs = x(1:n);
            bm = mean(xs(randi(rs, n, n, B)), 1);
            ci = prctile(bm, [2.5 97.5]);
            rows(end+1, :) = {E.strats{is}, mets{m,1}, n, mean(xs), ci(1), ci(2), ...
                100*(ci(2) - ci(1))/2/abs(mean(x))}; %#ok<AGROW>
        end
    end
end
CV = cell2table(rows, 'VariableNames', {'Strategy', 'Metric', 'nDays', 'Mean', 'CI_low', 'CI_high', ...
    'HalfWidth_pct_of_final'});
writetable(CV, fullfile(root, 'results', 'convergence.csv'));
% running mean (for the figure)
run = struct();
for is = [1 4]
    for m = 1:size(mets, 1)
        x = squeeze(R.Mall(ip, 1, is, col(mets{m,1}), :)) * mets{m,3};
        run.(sprintf('S%d_%s', is, mets{m,1})) = cumsum(x(:)) ./ (1:numel(x))';
    end
end
% ---------------- (2) paired differences --------------------------------------------
PD = paired(R, mets, B, rs);
writetable(PD, fullfile(root, 'results', 'paired_differences.csv'));
fs = fullfile(root, 'results', 'mc_results_strat.mat');       % S2b, S4-FE, S5 (P1.4)
if isfile(fs)
    R2 = load(fs, 'Mall', 'names', 'E', 'info');
    PD2 = paired(R2, mets, B, rs, R2.info.itList);
    writetable(PD2, fullfile(root, 'results', 'paired_differences_strat.csv'));
end
ST.CV = CV; ST.PD = PD; ST.run = run;
save(fullfile(root, 'results', 'statistics.mat'), 'ST');
end

function PD = paired(R, mets, B, rs, itList)
% paired differences of every strategy against S1 (alpha = 100 %)
E = R.E; nm = R.names; ip = find(E.pens == 1); col = @(n) strcmp(nm, n);
if nargin < 5, itList = 1:numel(E.techs); end
rows = {};
for it = itList
    for is = 2:numel(E.strats)
        for m = 1:size(mets, 1)
            x1 = squeeze(R.Mall(ip, it, 1, col(mets{m,1}), :)) * mets{m,3};
            xs = squeeze(R.Mall(ip, it, is, col(mets{m,1}), :)) * mets{m,3};
            d = xs - x1; n = numel(d);
            bm = mean(d(randi(rs, n, n, B)), 1);
            ci = prctile(bm, [2.5 97.5]);
            % unpaired interval for comparison (independent resampling of both)
            bu = mean(xs(randi(rs, n, n, B)), 1) - mean(x1(randi(rs, n, n, B)), 1);
            cu = prctile(bu, [2.5 97.5]);
            rows(end+1, :) = {E.techs{it}, sprintf('%s-S1', E.strats{is}), mets{m,1}, mean(d), ci(1), ci(2), ...
                cu(1), cu(2), mean(d > 0)}; %#ok<AGROW>
        end
    end
end
PD = cell2table(rows, 'VariableNames', {'Technology', 'Comparison', 'Metric', 'MeanDiff', 'CI_low', ...
    'CI_high', 'Unpaired_CI_low', 'Unpaired_CI_high', 'ShareDaysPositive'});
end
