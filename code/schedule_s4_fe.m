function [Pk, Edel] = schedule_s4_fe(arr, dep, Pmax, Ereq, Bkw, epsD, epsE, epsB, E)
%SCHEDULE_S4_FE  Valley filling (S4) planned on forecasts and executed on actuals.
%   Planning (day-ahead, no real-time re-optimisation): the LP of schedule_s4_lp.m
%   is solved with forecast plug-out times dep + epsD - margin (h), forecast
%   energies Ereq.*(1 + epsE) and a forecast base load Bkw.*(1 + epsB).
%   Execution: each vehicle follows its planned power while it is actually plugged
%   in (arr <= t < dep) and stops when its actual energy Ereq has been delivered.
%   Fallback: a charger whose battery is not full when its planned schedule ends
%   continues at full power until full or plug-out (local rule, no communication).
%   Energy not delivered before the actual plug-out is unserved.
T = E.T; dt = E.dt_h;
depF = max(dep + epsD - E.S4FE.margin_h, arr + dt);       % forecast plug-out (after arrival)
EF = max(Ereq .* (1 + epsE), 0);
BF = Bkw .* (1 + epsB);
Pplan = schedule_s4_lp(arr, depF, Pmax, EF, BF, E);
slot0 = E.t0_h + (0:T-1)*dt; slot1 = slot0 + dt;
avail = min(1, max(0, min(dep, slot1) - max(arr, slot0)) / dt);  % actual availability fraction
n = numel(arr);
% end of the planned schedule (first slot after the last slot with planned power)
anyP = Pplan > 1e-9;
[~, lastRev] = max(fliplr(anyP), [], 2);
tEnd = T - lastRev + 2; tEnd(~any(anyP, 2)) = 1;
after = (1:T) >= tEnd;                                    % n x T fallback region
Pk = zeros(n, T); cum = zeros(n, 1);
for t = 1:T
    p = Pplan(:, t) .* avail(:, t);
    p(after(:, t)) = Pmax(after(:, t)) .* avail(after(:, t), t);
    p = min(p, max(0, Ereq - cum) / dt);                  % stop when full
    Pk(:, t) = p; cum = cum + p*dt;
end
Edel = min(cum, Ereq);
end
