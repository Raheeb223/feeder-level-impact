function run_scenarios(root, nMC, tags)
%RUN_SCENARIOS  Revision R1 scenario runs (P0.2-P0.4).
%   _de100 : main study (72 cases) on the fully de-embedded base shape
%   _de50  : 50 % of today's fleet de-embedded (lead-acid, 0 and 100 %)
%   _de25, _de75 : further shares f for the sweep of f (R2; as _de50)
%   _ecal  : energy-calibrated lead-acid fleet (10-12 kWh/day, CPD2025)
%   _ecalL : energy-calibrated fleet with a later plug-out (longer window)
%   _host  : additional fleet density 0-500 % (lead-acid and Li-ion)
%   tags (optional): cell array, subset of the runs above (default: all).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 2, nMC = []; end
E0 = ev_parameters();
sw = arrayfun(@(f) sprintf('_de%d', f), 100*E0.deembedSweep, 'UniformOutput', false);
if nargin < 3 || isempty(tags), tags = [{'_de100', '_de50'}, sw, {'_ecal', '_ecalL', '_host'}]; end
two = @(E) setfield(E, 'pens', [0 1]); %#ok<SFLD>
cal = @(E) calib(two(E));
if ismember('_de100', tags), run_montecarlo(root, nMC, '_de100', struct('baseShape', 'de100')); end
if ismember('_de50', tags), run_montecarlo(root, nMC, '_de50', struct('baseShape', 'de50', 'itList', 1), two); end
for k = find(ismember(sw, tags))     % R2: sweep of f (lead-acid, 0 and 100 %)
    run_montecarlo(root, nMC, sw{k}, struct('baseShape', sw{k}(2:end), 'itList', 1), two);
end
if ismember('_ecal', tags), run_montecarlo(root, nMC, '_ecal', struct('itList', 1), cal); end
if ismember('_ecalL', tags), run_montecarlo(root, nMC, '_ecalL', struct('itList', 1, 'depShift', ...
    E0.cal.depShiftLong), cal); end
nH = nMC; if isempty(nH), nH = E0.host.nMC; end
if ismember('_host', tags), run_montecarlo(root, nH, '_host', struct('itList', [1 3]), @(E) setfield(E, 'pens', E.host.pens)); end %#ok<SFLD>
end

function E = calib(E)
E.share60V = E.cal.share60V;
E.Ah_LA = E.cal.Ah_LA;
E.DoD = E.cal.DoD;
end
