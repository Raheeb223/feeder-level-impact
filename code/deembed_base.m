function DE = deembed_base(root)
%DEEMBED_BASE  Remove an estimate of today's E3W charging from the 2023 base load.
%   The 2023 PGCB national demand already contains the charging of the
%   existing E3W fleet. This function
%     (1) estimates the mean per-vehicle uncontrolled (S1) charging profile of
%         a present-day (all lead-acid) vehicle by sampling the fleet model,
%     (2) reports the E3W share of 2023 national energy for the model energy
%         and for the 10-12 kWh/day field range (CPD2025),
%     (3) subtracts f x N_BD x (per-vehicle profile) from every day of the
%         PGCB series for grid-connected fractions f in E.deembedFrac, and
%         re-normalises each result to its annual peak.
%   Output: data/base_profiles_deembedded.mat (struct DE) and
%           results/embedded_share.csv
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
E = apply_pq_to_params(root, ev_parameters());
B = load(fullfile(root, 'data', 'base_profiles.mat'));
% ---- (1) per-vehicle S1 profile, present fleet (lead-acid, charger A)
nV = 200000;
rs = RandStream('mt19937ar', 'Seed', E.seed - 1);      % own stream (not used by the MC days)
E1 = E; E1.pens = 1;
F = sample_fleet(E1, nV, rs);
Pmax = (E.Pdc_LA(1) + diff(E.Pdc_LA)*F.uPdc) / E.etaCh_LA;
Ereq = F.Edrive / (E.etaCh_LA * E.etaBat_LA);
[Pk, Edel] = schedule_rule(F.arr, F.arr, F.dep, Pmax, Ereq, E);
p96 = mean(Pk, 1);                                     % kW per vehicle, 12:00 -> 12:00
ts = E.t0_h + (0:E.T-1)*E.dt_h;
hod = mod(floor(ts), 24);                              % clock hour of each step
p24 = accumarray(hod(:) + 1, p96(:), [24 1], @mean)';  % kW per vehicle by clock hour
DE.pVeh24 = p24;
DE.EgridModel = mean(Ereq);                            % kWh per vehicle per day (required)
DE.EdelModel = mean(Edel);                             % kWh per vehicle per day (delivered, S1)
% ---- (2) E3W share of national energy
Eday_nat_MWh = mean(B.D(:)) * 24;                      % mean 2023 daily energy (MWh)
EF = [DE.EdelModel, E.Efield_kWh];
DE.share = E.nE3W_BD * EF / 1000 / Eday_nat_MWh;       % fraction of national energy
DE.shareLabels = [{'model'}, arrayfun(@(x) sprintf('%g kWh', x), E.Efield_kWh, 'UniformOutput', false)];
% ---- (3) de-embedded shapes
DE.frac = E.deembedFrac;
DE.Dnorm = cell(1, numel(DE.frac));
DE.peakShift = nan(1, numel(DE.frac));
Pnat24 = E.nE3W_BD * p24 / 1000;                       % MW by clock hour (f = 1)
DE.PnatPeakMW = max(Pnat24);
for j = 1:numel(DE.frac)
    Dd = B.D - DE.frac(j) * Pnat24;                    % 365 x 24
    DE.Dnorm{j} = Dd / max(Dd(:));
    DE.peakMW(j) = max(Dd(:));
    % mean diurnal shape and hour of its maximum
    DE.meanShape(j, :) = mean(DE.Dnorm{j}, 1);
    [~, DE.peakHour(j)] = max(mean(Dd, 1)); DE.peakHour(j) = DE.peakHour(j) - 1;
end
DE.meanShapeOrig = mean(B.Dnorm, 1);
[~, DE.peakHourOrig] = max(mean(B.D, 1)); DE.peakHourOrig = DE.peakHourOrig - 1;
% summer (Apr-Sep) evening peak hour, original and de-embedded
dates = datetime(2023,1,1) + days(0:364);
su = ismember(month(dates), 4:9);
[~, DE.peakHourSummerOrig] = max(mean(B.D(su,:), 1)); DE.peakHourSummerOrig = DE.peakHourSummerOrig - 1;
for j = 1:numel(DE.frac)
    Dd = B.D - DE.frac(j) * Pnat24;
    [~, h] = max(mean(Dd(su,:), 1)); DE.peakHourSummer(j) = h - 1;
end
% ---- (4) sweep of f (R2): all shares in steps of 0.25, with the lowest night residual
DE.sweepFrac = unique([E.deembedFrac(:)' E.deembedSweep(:)']);
DE.DnormSweep = cell(1, numel(DE.sweepFrac));
for j = 1:numel(DE.sweepFrac)
    Dd = B.D - DE.sweepFrac(j) * Pnat24;
    DE.DnormSweep{j} = Dd / max(Dd(:));
    DE.sweepMinResidual(j) = min(Dd(:) ./ B.D(:));        % lowest residual share of any hour
    [~, h] = max(mean(Dd(su,:), 1)); DE.sweepPeakHourSummer(j) = h - 1;
end
save(fullfile(root, 'data', 'base_profiles_deembedded.mat'), 'DE');
T = table(DE.shareLabels', [DE.EdelModel E.Efield_kWh]', 100*DE.share', ...
    'VariableNames', {'Energy_basis', 'kWh_per_vehicle_day', 'Share_of_2023_national_energy_pct'});
writetable(T, fullfile(root, 'results', 'embedded_share.csv'));
fprintf('deembed_base: E3W share of 2023 energy %s %%; national S1 peak %.0f MW\n', ...
    mat2str(round(100*DE.share, 1)), DE.PnatPeakMW);
end
