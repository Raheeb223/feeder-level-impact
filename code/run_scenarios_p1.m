function run_scenarios_p1(root, nMC, tags)
%RUN_SCENARIOS_P1  Revision R1, step P1 scenario runs (additional fleet 0 and 100 %
%   unless stated; lead-acid = charger A, Li-ion = charger B).
%   _v103, _v105 : substation voltage 1.03 / 1.05 pu (P1.1)
%   _res         : residential base-load shape (flat industrial share removed, P1.3)
%   _f69         : IEEE 69-bus feeder, all penetration levels (P1.2)
%   _strat       : S1, S2, S2b, S3, S4, S4-FE, S5 (P1.4)
%   _taper       : lead-acid charging taper from the Simscape EMF sweep (P1.8)
%   Requires results/pq_taper.csv (run_pq_extensions.m) for _taper.
%   tags (optional): cell array, subset of the runs above (default: all).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 2, nMC = []; end
if nargin < 3 || isempty(tags), tags = {'_v103', '_v105', '_res', '_f69', '_strat', '_taper'}; end
E0 = ev_parameters();
two = @(E) setfield(E, 'pens', [0 1]); %#ok<SFLD>
LALI = [1 3];
if ismember('_v103', tags), run_montecarlo(root, nMC, '_v103', struct('itList', LALI, 'Vsub', E0.VsubList(2)), two); end
if ismember('_v105', tags), run_montecarlo(root, nMC, '_v105', struct('itList', LALI, 'Vsub', E0.VsubList(3)), two); end
if ismember('_res', tags), run_montecarlo(root, nMC, '_res', struct('itList', LALI, 'baseShape', 'res'), two); end
if ismember('_f69', tags), run_montecarlo(root, nMC, '_f69', struct('itList', LALI, 'feeder', '69')); end
if ismember('_strat', tags), run_montecarlo(root, nMC, '_strat', struct('itList', LALI), @(E) strat7(two(E))); end
if ismember('_taper', tags), run_montecarlo(root, nMC, '_taper', struct('itList', 1, 'taper', true), two); end
end

function E = strat7(E)
E.strats = {'S1', 'S2', 'S2b', 'S3', 'S4', 'S4FE', 'S5'};
E.stratNames = {'S1 uncontrolled', 'S2 timer-delayed', 'S2b randomised start', 'S3 TOU-aware', ...
    'S4 valley-filling (LP)', 'S4-FE valley filling with forecast errors', 'S5 transformer-aware LP'};
end
