function [Pk, Edel, info] = schedule_s4_lp(arr, dep, Pmax, Ereq, Bkw, E)
%SCHEDULE_S4_LP  Optimised valley-filling charging (strategy S4).
%   Minimises sum_t phi(L_t), with L_t = B_t + sum_i p_it the feeder demand
%   (MW) and phi a piecewise-linear under-approximation of L^2 built from
%   E.S4.nSeg tangents (valley filling; cf. Gan et al. 2013, Sortomme et
%   al. 2011), subject to each vehicle's plug-in window, charger rating
%   and energy requirement. Unmet energy s_i is allowed with a large
%   penalty, so the LP is always feasible and s_i is the unserved energy.
%   Solved with linprog (dual simplex).
T = E.T; dt = E.dt_h; n = numel(arr);
slot0 = E.t0_h + (0:T-1)*dt;  slot1 = slot0 + dt;
frac = max(0, min(dep, slot1) - max(arr, slot0)) / dt;      % n x T availability
[ii, tt] = find(frac > 1e-9);
np = numel(ii);
ub_p = Pmax(ii) .* frac(sub2ind([n T], ii, tt)) / 1000;     % MW
% variable vector x = [p (np); s (n); L (T); y (T)]
iS = np + (1:n); iL = np + n + (1:T); iY = np + n + T + (1:T);
nx = np + n + 2*T;
B = Bkw(:)'/1000;                                            % MW
% energy balance per vehicle: sum_t p dt + s = Ereq
Aeq1 = sparse([ii; (1:n)'], [(1:np)'; iS'], [dt*ones(np,1); ones(n,1)], n, nx);
beq1 = Ereq/1000;                                            % MWh
% aggregate demand definition: L_t - sum_i p_it = B_t
Aeq2 = sparse([tt; (1:T)'], [(1:np)'; iL'], [-ones(np,1); ones(T,1)], T, nx);
beq2 = B';
% tangents of L^2 at points Lk:  y_t >= 2 Lk L_t - Lk^2
K = E.S4.nSeg;
Lk = linspace(min(B), max(B) + 0.25*sum(Pmax)/1000, K)';
rows = (1:K*T)';
tIdx = repmat((1:T)', K, 1); kIdx = repelem((1:K)', T);
Ain = sparse([rows; rows], [iL(tIdx)'; iY(tIdx)'], [2*Lk(kIdx); -ones(K*T,1)], K*T, nx);
bin = Lk(kIdx).^2;
f = zeros(nx,1); f(iY) = 1; f(iS) = E.S4.Mshort;
lb = [zeros(np,1); zeros(n,1); -inf(T,1); -inf(T,1)];
ub = [ub_p; Ereq/1000; inf(T,1); inf(T,1)];
opts = optimoptions('linprog', 'Algorithm', 'dual-simplex', 'Display', 'off');
[x, ~, flag] = linprog(f, Ain, bin, [Aeq1; Aeq2], [beq1; beq2], lb, ub, opts);
info.flag = flag;
if flag ~= 1
    error('schedule_s4_lp:fail', 'linprog exit flag %d', flag);
end
Pk = zeros(n, T);
Pk(sub2ind([n T], ii, tt)) = max(0, x(1:np)) * 1000;          % kW
Edel = sum(Pk, 2) * dt;
info.unservedMWh = sum(x(iS));
end
