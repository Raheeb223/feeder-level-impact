function HC = analyse_hosting(root)
%ANALYSE_HOSTING  Hosting capacity per strategy and fleet technology (P0.4).
%   Hosting capacity = largest fleet before the first limit is reached:
%     voltage  : 95th-percentile day of the largest E3W-induced voltage drop
%                > E.host.dVlim (feeder: any bus; garage: transformer drop)
%     thermal  : annual equivalent ageing of any transformer > 8760 h/yr
%                (F_EQA > 1, IEEE C57.91), harmonic losses included
%     harmonics: IEEE 519-2022 limit utilisation at the transformer LV terminals
%                (95th percentile of the day, averaged over days) > 1
%   The fleet axis is linearly interpolated between simulated levels; a value
%   equal to the largest simulated level with flag '>' means no limit was reached.
%   HarmScaleCrit (R2): factor on all harmonic currents below which the harmonic limit
%   is no longer the first one reached (crit_scale).
%   Outputs: results/hosting_feeder.csv, results/hosting_garage.csv
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
E = ev_parameters();
% ---------------- feeder (IEEE 33-bus, reference/any transformer) -------------
R = load(fullfile(root, 'results', 'mc_results_host.mat'));
nm = R.names; x = 100*R.E.pens(:);
iDV = strcmp(nm, 'dVmax_pu'); iU = strcmp(nm, 'HarmUtil95_ref');
rows = {};
for it = R.info.itList
    for is = 1:numel(R.E.strats)
        dv = squeeze(prctile(R.Mall(:, it, is, iDV, :), 95, 5));
        fe = 8760 * max(squeeze(R.prof.FEQAbus(:, it, is, :)), [], 2);
        u = squeeze(mean(R.Mall(:, it, is, iU, :), 5, 'omitnan')); u(1) = 0;
        [hV, fV] = first_cross(x, dv, E.host.dVlim);
        [hT, fT] = first_cross(x, fe, 8760*E.host.FEQAlim);
        [hH, fH] = first_cross(x, u, 1);
        [h, j] = min([hV hT hH]); lims = {'voltage', 'thermal', 'harmonics'};
        fl = {fV, fT, fH};
        sc = crit_scale(x, u, hV, fV, hT, fT);
        rows(end+1, :) = {R.E.techs{it}, R.E.strats{is}, hV, fV, hT, fT, hH, fH, h, ...
            ternary(isempty(fl{j}), lims{j}, 'none'), sc}; %#ok<AGROW>
    end
end
HC.feeder = cell2table(rows, 'VariableNames', {'Technology', 'Strategy', ...
    'HC_voltage_pct', 'flagV', 'HC_thermal_pct', 'flagT', 'HC_harmonic_pct', 'flagH', ...
    'HC_pct', 'BindingLimit', 'HarmScaleCrit'});
writetable(HC.feeder, fullfile(root, 'results', 'hosting_feeder.csv'));
% ---------------- garage hotspot ----------------------------------------------
S = readtable(fullfile(root, 'results', 'garage_summary.csv'));
g = E.gar; rows = {};
for Sk = g.Skva
    for pl = g.preload
        for te = unique(S.Technology)'
            for st = E.strats
                q = S(S.S_kVA == Sk & abs(S.Preload - pl) < 1e-9 & strcmp(S.Technology, te{1}) ...
                    & strcmp(S.Strategy, st{1}), :);
                q = sortrows(q, 'N');
                [hV, fV] = first_cross(q.N, q.dVmax_p95_pu, E.host.dVlim);
                [hT, fT] = first_cross(q.N, q.AgeingHoursPerYear_harm, 8760*E.host.FEQAlim);
                [hH, fH] = first_cross(q.N, q.HarmUtil95_mean, 1);
                [h, j] = min([hV hT hH]); lims = {'voltage', 'thermal', 'harmonics'};
                fl = {fV, fT, fH};
                sc = crit_scale(q.N, q.HarmUtil95_mean, hV, fV, hT, fT);
                rows(end+1, :) = {Sk, pl, te{1}, st{1}, hV, fV, hT, fT, hH, fH, h, ...
                    ternary(isempty(fl{j}), lims{j}, 'none'), q.AgeingHoursPerYear_harm(1), sc}; %#ok<AGROW>
            end
        end
    end
end
HC.garage = cell2table(rows, 'VariableNames', {'S_kVA', 'Preload', 'Technology', 'Strategy', ...
    'HC_voltage_N', 'flagV', 'HC_thermal_N', 'flagT', 'HC_harmonic_N', 'flagH', 'HC_N', ...
    'BindingLimit', 'AgeingNoGarage_h', 'HarmScaleCrit'});
writetable(HC.garage, fullfile(root, 'results', 'hosting_garage.csv'));
end

function s = crit_scale(x, u, hV, fV, hT, fT)
%CRIT_SCALE  Break-even scaling of all harmonic currents (R2). The IEEE 519 utilisation
%   is linear in the harmonic currents, so with currents scaled by s it is s*u(x).
%   The harmonic limit is reached before the voltage and thermal limits as long as
%   s > 1/u(xN), xN = the first of the voltage and thermal hosting capacities.
%   The small change of the harmonic losses with s is neglected (it would lower the
%   ageing and raise xN, so the true break-even scale is slightly lower).
%   NaN if neither the voltage nor the thermal limit is reached in the simulated range.
xN = min([hV(isempty(fV)) hT(isempty(fT))]);
if isempty(xN), s = nan; return; end
s = 1 / interp1(x(:), u(:), xN);
end

function [h, flag] = first_cross(x, y, lim)
%FIRST_CROSS  Largest x before y first exceeds lim (linear interpolation).
%   flag = '>' if the limit is never reached ('' otherwise; h = 0 if already
%   exceeded at the first level).
x = x(:); y = y(:); flag = '';
k = find(y > lim, 1);
if isempty(k), h = x(end); flag = '>'; return; end
if k == 1, h = x(1); return; end
h = x(k-1) + (lim - y(k-1)) * (x(k) - x(k-1)) / (y(k) - y(k-1));
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
