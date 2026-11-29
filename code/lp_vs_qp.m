function LQ = lp_vs_qp(root, nDays)
%LP_VS_QP  Accuracy of the 12-tangent LP of S4 against the exact QP (P1.4).
%   For nDays Monte Carlo days (additional lead-acid fleet, alpha = 100 %) the
%   valley-filling problem is solved (a) as the LP of schedule_s4_lp.m and (b) as
%   the exact quadratic programme  min sum_t L_t^2 + M sum_i s_i  (quadprog,
%   interior-point-convex) with the same constraints. Reported: relative gap of the
%   quadratic objective sum_t L_t^2 evaluated at both solutions, difference of the
%   daily peak and of the unserved energy. Output: results/lp_vs_qp.csv
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 2, nDays = 30; end
E = apply_pq_to_params(root, ev_parameters());
ctx = mc_context(root, E, struct('ipList', find(E.pens == 1), 'itList', 1, 'isList', 4));
rows = {};
for k = 1:nDays
    [arr, dep, Pmax, Ereq, Bkw] = day_inputs(ctx, k);
    t1 = tic; [PkL, EdL] = schedule_s4_lp(arr, dep, Pmax, Ereq, Bkw, E); tL = toc(t1);
    t2 = tic; [PkQ, EdQ] = s4_qp(arr, dep, Pmax, Ereq, Bkw, E); tQ = toc(t2);
    LL = Bkw + sum(PkL, 1); LQ_ = Bkw + sum(PkQ, 1);
    JL = sum((LL/1e3).^2); JQ = sum((LQ_/1e3).^2);
    rows(end+1, :) = {k, 100*(JL - JQ)/JQ, max(LL) - max(LQ_), sum(Ereq - EdL) - sum(Ereq - EdQ), tL, tQ}; %#ok<AGROW>
end
LQ = cell2table(rows, 'VariableNames', {'Day', 'ObjectiveGap_pct', 'PeakDiff_kW', 'UnservedDiff_kWh', ...
    'TimeLP_s', 'TimeQP_s'});
writetable(LQ, fullfile(root, 'results', 'lp_vs_qp.csv'));
fprintf('LP vs QP: mean objective gap %.4f %%, max |peak diff| %.2f kW\n', mean(LQ.ObjectiveGap_pct), max(abs(LQ.PeakDiff_kW)));
end

function [arr, dep, Pmax, Ereq, Bkw] = day_inputs(ctx, k)
% reproduce the inputs of simulate_day.m for day k (lead-acid, alpha = 100 %)
E = ctx.E; net = ctx.net; T = E.T; dt = E.dt_h;
rs = RandStream('mt19937ar', 'Seed', E.seed + k);
d = ctx.dayPool(randi(rs, numel(ctx.dayPool)));
F = sample_fleet(E, ctx.N100, rs);
d2 = mod(d, 365) + 1; ts = E.t0_h + (0:T-1)*dt;
m = interp1(12:36, [ctx.Dnorm(d, 13:24) ctx.Dnorm(d2, 1:13)], ts);
Bkw = sum(net.P * m, 1);
sel = F.rank <= F.Nbus100;
isLi = F.uTech(sel) < E.liShare(1);
Pdc = (E.Pdc_LA(1) + diff(E.Pdc_LA)*F.uPdc(sel)).*~isLi + (E.Pdc_LI(1) + diff(E.Pdc_LI)*F.uPdc(sel)).*isLi;
etaCh = E.etaCh_LA*~isLi + E.etaCh_LI*isLi; etaB = E.etaBat_LA*~isLi + E.etaBat_LI*isLi;
Pmax = Pdc ./ etaCh; Ereq = F.Edrive(sel) ./ (etaCh .* etaB);
arr = F.arr(sel); dep = F.dep(sel);
end

function [Pk, Edel] = s4_qp(arr, dep, Pmax, Ereq, Bkw, E)
T = E.T; dt = E.dt_h; n = numel(arr);
slot0 = E.t0_h + (0:T-1)*dt; slot1 = slot0 + dt;
frac = max(0, min(dep, slot1) - max(arr, slot0)) / dt;
[ii, tt] = find(frac > 1e-9); np = numel(ii);
ub_p = Pmax(ii) .* frac(sub2ind([n T], ii, tt)) / 1000;
iS = np + (1:n); iL = np + n + (1:T); nx = np + n + T;
B = Bkw(:)'/1000;
Aeq1 = sparse([ii; (1:n)'], [(1:np)'; iS'], [dt*ones(np,1); ones(n,1)], n, nx);
Aeq2 = sparse([tt; (1:T)'], [(1:np)'; iL'], [-ones(np,1); ones(T,1)], T, nx);
H = sparse(iL, iL, 2, nx, nx);
f = zeros(nx, 1); f(iS) = E.S4.Mshort;
lb = [zeros(np,1); zeros(n,1); -inf(T,1)]; ub = [ub_p; Ereq/1000; inf(T,1)];
opts = optimoptions('quadprog', 'Algorithm', 'interior-point-convex', 'Display', 'off', ...
    'OptimalityTolerance', 1e-10, 'ConstraintTolerance', 1e-10);
x = quadprog(H, f, [], [], [Aeq1; Aeq2], [Ereq/1000; B'], lb, ub, [], opts);
Pk = zeros(n, T); Pk(sub2ind([n T], ii, tt)) = max(0, x(1:np))*1000;
Edel = sum(Pk, 2)*dt;
end
