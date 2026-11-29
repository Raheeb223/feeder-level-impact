function RS = residential_shape(root)
%RESIDENTIAL_SHAPE  Residential-type base-load shape (P1.3, ASSUMPTION).
%   No verifiable measured hourly profile of Bangladeshi residential feeders was
%   found. A residential/mixed-feeder shape is therefore constructed from the 2023
%   national demand by removing an industrial component that is assumed flat over
%   the day and equal to a share s_ind of the mean national demand:
%       D_res(d,h) = D(d,h) - s_ind * mean(D)
%   and re-normalised to its annual maximum. s_ind = E.res.sInd (ASSUMPTION).
%   Output: data/base_profiles_residential.mat (RS.Dnorm, RS.sInd, RS.peakHour...)
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
E = ev_parameters();
B = load(fullfile(root, 'data', 'base_profiles.mat'));
RS.sInd = E.res.sInd;
Dr = B.D - RS.sInd * mean(B.D(:));
RS.Dnorm = Dr / max(Dr(:));
RS.loadFactor = mean(Dr(:)) / max(Dr(:));
[~, h] = max(mean(Dr, 1)); RS.peakHour = h - 1;
RS.meanShape = mean(RS.Dnorm, 1);
save(fullfile(root, 'data', 'base_profiles_residential.mat'), 'RS');
fprintf('residential_shape: s_ind = %.2f, load factor %.2f (national %.2f)\n', RS.sInd, RS.loadFactor, B.info.loadFactor);
end
