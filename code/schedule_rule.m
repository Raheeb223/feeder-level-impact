function [Pk, Edel] = schedule_rule(ts, arr, dep, Pmax, Ereq, E)
%SCHEDULE_RULE  Constant-power charging from start time ts (S1, S2, S3).
%   ts, arr, dep : n x 1 start, plug-in and plug-out times (h, from 00:00 of day d)
%   Pmax         : n x 1 grid-side charger power (kW)
%   Ereq         : n x 1 grid energy required (kWh)
%   Returns Pk (n x T, kW, slot-average power) and delivered energy Edel (kWh).
%   Charging stops when the energy is delivered or the vehicle leaves.
T = E.T; dt = E.dt_h;
slot0 = E.t0_h + (0:T-1)*dt;  slot1 = slot0 + dt;           % 1 x T
ts = max(ts, arr);
te = min(ts + Ereq./Pmax, dep);
te = max(te, ts);
ov = max(0, min(te, slot1) - max(ts, slot0));               % n x T hours
Pk = Pmax .* ov / dt;
Edel = sum(Pk, 2) * dt;
end
