function prepare_data(root)
%PREPARE_DATA  Build clean model inputs from the raw downloaded data.
%   Inputs (raw, downloaded once; see data/README_data.md):
%     data/nasa_power_raw.csv         NASA POWER hourly T2M, Dhaka, 2023 (LST)
%     data/raw_pgcb/PGCB_date_power_demand.xlsx  UCI PGCB hourly dataset
%   Outputs:
%     data/dhaka_temp.csv             365x24 hourly ambient temperature (degC)
%     data/base_profile_2023.csv      365x24 national demand (MW; PGCB demand, which includes load shedding)
%     data/base_profiles.mat          same, plus normalised profiles
%   The base-load multiplier is demand/max(demand) over 2023, so that the
%   IEEE 33-bus nominal load corresponds to the 2023 annual peak hour.

if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
dd = fullfile(root, 'data');

%% ---- NASA POWER temperature ------------------------------------------
fid = fopen(fullfile(dd, 'nasa_power_raw.csv'));
nskip = 0;
while true
    l = fgetl(fid); nskip = nskip + 1;
    if contains(l, '-END HEADER-'), break; end
end
fclose(fid);
opts = detectImportOptions(fullfile(dd, 'nasa_power_raw.csv'), 'NumHeaderLines', nskip);
T = readtable(fullfile(dd, 'nasa_power_raw.csv'), opts);
assert(height(T) == 8760, 'NASA POWER file must contain 8760 hourly rows for 2023');
assert(all(T.T2M > -100), 'NASA POWER file contains missing values (-999)');
Tamb = reshape(T.T2M, 24, 365)';                 % 365 x 24 (rows = days)
writematrix(Tamb, fullfile(dd, 'dhaka_temp.csv'));

%% ---- PGCB hourly demand ---------------------------------------------
G = readtable(fullfile(dd, 'raw_pgcb', 'PGCB_date_power_demand.xlsx'));
dt = G.datetime;
toNum = @(c) str2double(string(c));
dem = toNum(G.demand_mw);
% PGCB demand_mw already equals generation + load shedding (checked: median |d-(g+s)| = 17 MW in shedding hours),
% so it is the un-curtailed demand estimate itself; shedding must not be added again.
tot = dem;                                       % un-curtailed demand estimate
% Timestamps such as 21:59:59 denote the hourly reading at 22:00.
dtr = dateshift(dt + seconds(1), 'start', 'hour');
keep = year(dtr) == 2023 & ~isnan(tot) & tot > 1000 & minute(dt + seconds(1)) == 0;
dtr = dtr(keep); tot = tot(keep);
[u, ~, ic] = unique(dtr);
totu = accumarray(ic, tot, [], @mean);           % average duplicate records
D = nan(365, 24);
doy = day(u, 'dayofyear'); hr = hour(u);
D(sub2ind(size(D), doy, hr + 1)) = totu;
nMissing = sum(isnan(D(:)));
% Fill isolated gaps by linear interpolation along the time axis.
v = reshape(D', [], 1);
idx = (1:numel(v))';
v(isnan(v)) = interp1(idx(~isnan(v)), v(~isnan(v)), idx(isnan(v)), 'linear', 'extrap');
% Remove data-entry outliers (e.g. a 117,222 MW record) with a Hampel filter:
% a value deviating more than 3 scaled MADs from the median of a +/-3 h
% window is replaced by that median.
[vh, isOut] = hampel(v, 3, 3);
% Keep only replacements of gross errors (>15 % deviation from local median);
% smaller flagged deviations are retained as genuine load variation.
gross = isOut & abs(v - vh) ./ vh > 0.15;
v(gross) = vh(gross);
info.nOutliersReplaced = sum(gross);
D = reshape(v, 24, 365)';
Dnorm = D / max(D(:));
writematrix(D, fullfile(dd, 'base_profile_2023.csv'));
writematrix(Dnorm, fullfile(dd, 'base_profile_2023_normalised.csv'));
info.nMissingHoursFilled = nMissing;
info.peakMW = max(D(:));
info.minMW = min(D(:));
info.meanMW = mean(D(:));
info.loadFactor = mean(D(:)) / max(D(:));
info.TambMax = max(Tamb(:)); info.TambMin = min(Tamb(:)); info.TambMean = mean(Tamb(:));
save(fullfile(dd, 'base_profiles.mat'), 'D', 'Dnorm', 'Tamb', 'info');
fprintf('prepare_data: PGCB 2023 peak %.0f MW, LF %.3f, %d missing hours filled; Tamb %.1f..%.1f C\n', ...
    info.peakMW, info.loadFactor, nMissing, info.TambMin, info.TambMax);
end
