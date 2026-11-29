function SA = run_sensitivity(root)
%RUN_SENSITIVITY  Phase 6: one-at-a-time sensitivity (tornado) analysis.
%   Base case: 100 % penetration, all lead-acid fleet, strategies S1 and S4.
%   Output: results/sensitivity.csv, results/sensitivity.mat
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
E0 = apply_pq_to_params(root, ev_parameters());
E0.nMC = E0.sens.nMC;
ip = numel(E0.pens); it = 1; isList = [1 4];
base = struct('useHarm', true, 'ipList', ip, 'itList', it, 'isList', isList);
V = {};  % {name, level label, opts, E modifier}
V(end+1,:) = {'Base', 'base', base, []};
V(end+1,:) = {'Charger power', '-30%', setf(base, 'Pscale', E0.sens.Pscale(1)), []};
V(end+1,:) = {'Charger power', '+30%', setf(base, 'Pscale', E0.sens.Pscale(2)), []};
V(end+1,:) = {'Plug-in time', '-1 h', setf(base, 'arrShift', E0.sens.arrShift(1)), []};
V(end+1,:) = {'Plug-in time', '+1 h', setf(base, 'arrShift', E0.sens.arrShift(2)), []};
V(end+1,:) = {'Ambient temperature', 'Jan (cool)', setf(base, 'tempMonths', E0.sens.tempMonths{1}), []};
V(end+1,:) = {'Ambient temperature', 'May (hot)', setf(base, 'tempMonths', E0.sens.tempMonths{2}), []};
V(end+1,:) = {'Transformer rating', 'x0.8', setf(base, 'kTR', E0.sens.kTR(1)), []};
V(end+1,:) = {'Transformer rating', 'x1.25', setf(base, 'kTR', E0.sens.kTR(2)), []};
V(end+1,:) = {'Li-ion share', '50%', base, 0.5};
V(end+1,:) = {'Li-ion share', '100%', base, 1.0};
V(end+1,:) = {'Fleet density (household demand)', 'x1.25 (0.8 kW/hh)', setf(base, 'PhhPeak_kW', E0.sens.PhhPeak(1)), []};
V(end+1,:) = {'Fleet density (household demand)', 'x0.83 (1.2 kW/hh)', setf(base, 'PhhPeak_kW', E0.sens.PhhPeak(2)), []};
names = mc_metric_names();
iV = strcmp(names, 'Vmin_pu'); iF = strcmp(names, 'FEQA_ref'); iFh = strcmp(names, 'FEQA_ref_harm');
iP = strcmp(names, 'Ppeak_kW'); iL = strcmp(names, 'Eloss_kWh'); iU = strcmp(names, 'Eunserved_kWh');
iT = strcmp(names, 'pctTimeBelow095');
rows = {};
for v = 1:size(V,1)
    E = E0;
    if ~isempty(V{v,4}), E.liShare(1) = V{v,4}; end
    ctx = mc_context(root, E, V{v,3});
    nM = numel(names);
    R = nan(numel(isList), nM, E.nMC);
    parfor k = 1:E.nMC
        Mk = simulate_day(ctx, k);
        R(:, :, k) = squeeze(Mk(ip, it, isList, :));
    end
    for j = 1:numel(isList)
        x = squeeze(R(j, :, :));
        rows(end+1, :) = {V{v,1}, V{v,2}, E.strats{isList(j)}, ...
            mean(x(iV,:)), prctile(x(iV,:), 5), mean(x(iT,:)), mean(x(iP,:)), mean(x(iL,:)), ...
            mean(x(iF,:))*8760, mean(x(iFh,:))*8760, mean(x(iU,:))}; %#ok<AGROW>
    end
    fprintf('Sensitivity %-34s %-18s done\n', V{v,1}, V{v,2});
end
SA = cell2table(rows, 'VariableNames', {'Parameter', 'Level', 'Strategy', 'Vmin_mean_pu', ...
    'Vmin_p5_pu', 'pctTimeBelow095_mean', 'Ppeak_mean_kW', 'Eloss_mean_kWh', ...
    'AgeingHoursPerYear_ref', 'AgeingHoursPerYear_ref_harm', 'Eunserved_mean_kWh'});
writetable(SA, fullfile(root, 'results', 'sensitivity.csv'));
save(fullfile(root, 'results', 'sensitivity.mat'), 'SA');
end

function s = setf(s, f, v)
s.(f) = v;
end
