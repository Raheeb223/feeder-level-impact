function [Pk, Edel, tFull] = schedule_taper(ts, arr, dep, Pnom, Ereq, DoD, E, tap)
%SCHEDULE_TAPER  Lead-acid charging with a tapering power (sensitivity case, P1.5).
%   Grid power of a line-frequency charger falls as the battery EMF rises:
%       p_i(t) = Pnom_i * g(e(SOC_i(t)))
%   with g(e) the grid power relative to the design EMF, from the Simscape EMF
%   sweep (results/pq_taper.csv, tap.e / tap.g), and e(SOC) the cell EMF during
%   charging (tap.socPts / tap.ePts, ASSUMPTION piecewise-linear). SOC rises from
%   1 - DoD_i to 1 in proportion to the delivered grid energy (Ereq_i brings the
%   battery to full charge). Charging starts at ts and stops when the energy is
%   delivered or the vehicle leaves. Integration with sub-steps of dt/nsub.
%   tFull : time (h) a vehicle would need for a full charge without a deadline.
T = E.T; dt = E.dt_h; nsub = 6; h = dt/nsub;
n = numel(ts);
ts = max(ts, arr);
Pk = zeros(n, T);
soc = 1 - DoD; Edl = zeros(n, 1);
gfun = @(s) interp1(tap.e, tap.g, interp1(tap.socPts, tap.ePts, min(max(s, 0), 1)), 'linear', 'extrap');
for k = 1:T
    for j = 1:nsub
        t = E.t0_h + (k-1)*dt + (j-1)*h;
        on = t >= ts & t < dep & Edl < Ereq - 1e-9;
        p = Pnom .* gfun(soc) .* on;
        dE = min(p*h, Ereq - Edl);
        Edl = Edl + dE;
        soc = soc + DoD .* dE ./ max(Ereq, eps);
        Pk(:, k) = Pk(:, k) + dE / dt;
    end
end
Edel = Edl;
if nargout > 2                                % unconstrained full-charge duration
    socF = 1 - DoD; e0 = zeros(n, 1); tFull = zeros(n, 1); done = false(n, 1);
    while ~all(done)
        p = Pnom .* gfun(socF);
        dE = min(p*h, Ereq - e0); dE(done) = 0;
        e0 = e0 + dE; socF = socF + DoD .* dE ./ max(Ereq, eps);
        tFull(~done) = tFull(~done) + h;
        done = done | e0 >= Ereq - 1e-9 | tFull > 48;
    end
end
end
