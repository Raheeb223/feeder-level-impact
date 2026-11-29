function GR = run_garage(root, nD)
%RUN_GARAGE  Garage-hotspot scenario over every day of 2023 (P0.4).
%   Output: results/garage_results.mat (daily metrics) and results/garage_summary.csv
%   (annual ageing, life, P95 limit utilisation, unserved energy per case).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
E = apply_pq_to_params(root, ev_parameters());
B = load(fullfile(root, 'data', 'base_profiles.mat'));
H = load(fullfile(root, 'results', 'pq_harmonic_ratios.mat'));
ctxG.E = E; ctxG.Dnorm = B.Dnorm; ctxG.Tamb = B.Tamb; ctxG.harm = H.harm;
ctxG.cfg = pq_config(); ctxG.zT = abs(2*ctxG.cfg.trR + 2j*ctxG.cfg.trX);
g = E.gar;
if nargin < 2 || isempty(nD), nD = 365; end           % every day of 2023
Gall = nan(numel(g.Skva), numel(g.preload), numel(g.N), numel(g.techs), numel(E.strats), 7, nD);
t0 = tic;
parfor d = 1:nD
    Gall(:, :, :, :, :, :, d) = simulate_garage_day(ctxG, d);
end
runtime = toc(t0);
rows = {};
for iSz = 1:numel(g.Skva)
    for iPl = 1:numel(g.preload)
        for iN = 1:numel(g.N)
            for jt = 1:numel(g.techs)
                for is = 1:numel(E.strats)
                    x = squeeze(Gall(iSz, iPl, iN, jt, is, :, :));   % 7 x nD
                    fe = mean(x(1,:));
                    rows(end+1, :) = {g.Skva(iSz), g.preload(iPl), g.N(iN), ...
                        E.techs{g.techs(jt)}, E.strats{is}, fe*8760, E.tr.life_h/(fe*8760), ...
                        max(x(2,:)), prctile(x(3,:), 95), mean(x(4,:)), mean(x(5,:)), ...
                        prctile(x(6,:), 95), mean(x(7,:))}; %#ok<AGROW>
                end
            end
        end
    end
end
S = cell2table(rows, 'VariableNames', {'S_kVA', 'Preload', 'N', 'Technology', 'Strategy', ...
    'AgeingHoursPerYear_harm', 'LifeYears', 'thetaHmax_year_C', 'Kmax_p95', 'pctUnserved_mean', ...
    'HarmUtil95_mean', 'dVmax_p95_pu', 'TDD95_mean_pct'});
writetable(S, fullfile(root, 'results', 'garage_summary.csv'));
info.runtime_s = runtime;
save(fullfile(root, 'results', 'garage_results.mat'), 'Gall', 'S', 'g', 'info', '-v7.3');
GR.S = S; GR.info = info;
fprintf('Garage hotspot: %d days, %.0f s\n', nD, runtime);
end
