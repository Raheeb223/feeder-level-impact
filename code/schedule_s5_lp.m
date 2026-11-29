function [Pk, Edel, info] = schedule_s5_lp(arr, dep, Pmax, Ereq, bus, Pb, Sr, E)
%SCHEDULE_S5_LP  Transformer-aware valley filling (strategy S5).
%   Minimises   sum_b sum_t (L_bt / S_r,b)^2  +  w * sum_t (L_t / L_ref)^2
%   where L_bt = P_b(t) + sum_{i at b} p_it is the active load of the transformer at
%   load point b (kW), S_r,b its rating (kVA) and L_t the feeder demand. Both
%   quadratics are replaced by tangent (piecewise-linear) under-approximations, as
%   in S4 (schedule_s4_lp.m). The feeder term (weight E.S5.wFeeder) keeps the
%   feeder peak from rising while transformer loading is levelled. Only load points
%   with vehicles get transformer variables. Unserved energy is penalised by M.
%   bus : n x 1 load point of each vehicle;  Pb : nbus x T base load (kW);
%   Sr  : nbus x 1 transformer ratings (kVA).
T = E.T; dt = E.dt_h; n = numel(arr);
slot0 = E.t0_h + (0:T-1)*dt; slot1 = slot0 + dt;
frac = max(0, min(dep, slot1) - max(arr, slot0)) / dt;
[ii, tt] = find(frac > 1e-9);
np = numel(ii);
ub_p = Pmax(ii) .* frac(sub2ind([n T], ii, tt));              % kW
bl = unique(bus); nB = numel(bl);
[~, bIdx] = ismember(bus, bl);                                % vehicle -> local index
% variables: p (np) | s (n) | x_bt (nB*T, loading pu) | y_bt (nB*T) | L_t (T) | z_t (T)
iS = np + (1:n); iX = np + n + (1:nB*T); iY = iX(end) + (1:nB*T);
iL = iY(end) + (1:T); iZ = iL(end) + (1:T); nx = iZ(end);
xIdx = @(b, t) (t - 1)*nB + b;                                % position inside block
% energy balance
Aeq1 = sparse([ii; (1:n)'], [(1:np)'; iS'], [dt*ones(np,1); ones(n,1)], n, nx);
beq1 = Ereq;
% transformer loading: Sr_b * x_bt - sum_{i at b} p_it = Pb_bt
rowsX = xIdx(bIdx(ii), tt);
Aeq2 = sparse([rowsX; (1:nB*T)'], [(1:np)'; iX'], [-ones(np,1); kron(ones(T,1), Sr(bl))], nB*T, nx);
beq2 = reshape(Pb(bl, :), [], 1);
% feeder demand: L_t - sum_i p_it = B_t
B = sum(Pb, 1);
Aeq3 = sparse([tt; (1:T)'], [(1:np)'; iL'], [-ones(np,1); ones(T,1)], T, nx);
beq3 = B';
% tangents
K = E.S5.nSeg;
xk = linspace(0, E.S5.xMax, K)';                              % pu loading points
r = (1:nB*T)'; rr = repmat(r, K, 1); kk = repelem((1:K)', nB*T);
A1 = sparse([(1:K*nB*T)'; (1:K*nB*T)'], [iX(rr)'; iY(rr)'], [2*xk(kk); -ones(K*nB*T,1)], K*nB*T, nx);
b1 = xk(kk).^2;
Lref = max(B);
Lk = linspace(min(B), max(B) + 0.25*sum(Pmax), K)' / Lref;
rt = repmat((1:T)', K, 1); kt = repelem((1:K)', T);
A2 = sparse([(1:K*T)'; (1:K*T)'], [iL(rt)'; iZ(rt)'], [2*Lk(kt)/Lref; -ones(K*T,1)], K*T, nx);
b2 = Lk(kt).^2;
f = zeros(nx, 1); f(iY) = 1; f(iZ) = E.S5.wFeeder * nB; f(iS) = E.S5.Mshort;
lb = [zeros(np,1); zeros(n,1); -inf(nB*T,1); -inf(nB*T,1); -inf(T,1); -inf(T,1)];
ub = [ub_p; Ereq; inf(nB*T,1); inf(nB*T,1); inf(T,1); inf(T,1)];
opts = optimoptions('linprog', 'Algorithm', 'dual-simplex', 'Display', 'off');
[x, ~, flag] = linprog(f, [A1; A2], [b1; b2], [Aeq1; Aeq2; Aeq3], [beq1; beq2; beq3], lb, ub, opts);
info.flag = flag;
if flag ~= 1, error('schedule_s5_lp:fail', 'linprog exit flag %d', flag); end
Pk = zeros(n, T);
Pk(sub2ind([n T], ii, tt)) = max(0, x(1:np));
Edel = sum(Pk, 2) * dt;
end
