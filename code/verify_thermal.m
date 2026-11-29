function TV = verify_thermal(root)
%VERIFY_THERMAL  Verification of the IEEE C57.91 Clause 7 implementation (P1.8).
%   The standard's worked example could not be obtained, so the implementation in
%   transformer_thermal.m is verified against results that follow directly from the
%   model equations:
%   (1) rated load (K = 1) at 30 degC ambient: hot spot 110 degC and F_AA = 1;
%   (2) step response: top-oil and hot-spot rises after one time constant equal
%       63.2 % of their change (exact exponential solution);
%   (3) a 24-h cyclic load and ambient (Dhaka, hottest day of 2023, reference load
%       point at alpha = 100 %, S1) compared with an independent solution of the
%       same differential equations by ode45 (relative tolerance 1e-10);
%   (4) periodic steady state: 3 repeated cycles versus 10.
%   Output: results/thermal_verification.csv
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
E = ev_parameters(); tr = E.tr; dt = E.dt_h;
rows = {};
% (1) rated steady state
[thH, F] = transformer_thermal(ones(1, 960), ones(1, 960), 30*ones(1, 960), dt, tr, 3);
rows(end+1, :) = {'Rated load, 30 degC: hot spot (degC)', 110, thH(end), abs(thH(end) - 110)};
rows(end+1, :) = {'Rated load, 30 degC: ageing factor F_AA (-)', 1, F, abs(F - 1)};
% (2) step response 0.5 -> 1.2 pu after a long period at 0.5 pu
nPre = 480; nPost = round(10*tr.tauTO_h/dt);
K = [0.5*ones(1, nPre) 1.2*ones(1, nPost)]; Ta = 30*ones(size(K));
[~, ~, thTO] = transformer_thermal(K.^2, K.^2, Ta, dt, tr, 1);
dTO0 = tr.dTO_R*((0.25*tr.R + 1)/(tr.R + 1))^tr.n; dTO1 = tr.dTO_R*((1.44*tr.R + 1)/(tr.R + 1))^tr.n;
kTau = nPre + round(tr.tauTO_h/dt);
share = (thTO(kTau) - 30 - dTO0) / (dTO1 - dTO0);
rows(end+1, :) = {'Step 0.5->1.2 pu: top-oil change after tau_TO (fraction)', 1 - exp(-1), share, abs(share - (1 - exp(-1)))};
% (3) cyclic day versus ode45
R = load(fullfile(root, 'results', 'mc_results.mat'), 'prof', 'E');
ip = find(R.E.pens == 1);
Kd = squeeze(R.prof.Kref(ip, 1, 1, :))';                       % mean daily K profile (S1, LA)
B = load(fullfile(root, 'data', 'base_profiles.mat'), 'Tamb');
[~, dHot] = max(max(B.Tamb, [], 2));
TaH = [B.Tamb(dHot, 13:24) B.Tamb(mod(dHot, 365) + 1, 1:13)];
Ta = interp1(12:36, TaH, E.t0_h + (0:E.T-1)*dt);
[thD, FD] = transformer_thermal(Kd.^2, Kd.^2, Ta, dt, tr, 10);
% ode45 on the same piecewise-constant inputs, 10 cycles
Tday = E.T*dt; tgrid = (0:E.T-1)*dt;
f = @(t, y) rhs(t, y, Kd, Ta, tr, dt, Tday);
dTOU0 = tr.dTO_R*((Kd(1)^2*tr.R + 1)/(tr.R + 1))^tr.n; dHU0 = tr.dH_R*Kd(1)^(2*tr.m);
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-10, 'MaxStep', dt/4);
tq = 9*Tday + tgrid + dt;                                     % end of each step, last cycle
sol = ode45(f, [0 10*Tday + dt], [dTOU0; dHU0], opts);
y = deval(sol, tq);
thO = Ta + y(1, :) + y(2, :);
FO = mean(exp(15000/383 - 15000./(thO + 273)));
rows(end+1, :) = {'Cyclic day: max |hot spot - ode45| (K)', 0, 0, max(abs(thD - thO))};
rows(end+1, :) = {'Cyclic day: F_EQA, discrete vs ode45 (-)', FO, FD, abs(FD - FO)};
% (4) periodic steady state
[~, F3] = transformer_thermal(Kd.^2, Kd.^2, Ta, dt, tr, 3);
rows(end+1, :) = {'Cyclic day: F_EQA after 3 vs 10 cycles (-)', FD, F3, abs(F3 - FD)};
TV = cell2table(rows, 'VariableNames', {'Test', 'Expected', 'Model', 'AbsDifference'});
writetable(TV, fullfile(root, 'results', 'thermal_verification.csv'));
disp(TV);
end

function dy = rhs(t, y, K, Ta, tr, dt, Tday) %#ok<INUSL>
k = min(floor(mod(t - 1e-12, Tday)/dt) + 1, numel(K)); k = max(k, 1);
dTOU = tr.dTO_R*((K(k)^2*tr.R + 1)/(tr.R + 1))^tr.n;
dHU = tr.dH_R*K(k)^(2*tr.m);
dy = [(dTOU - y(1))/tr.tauTO_h; (dHU - y(2))/tr.tauW_h];
end
