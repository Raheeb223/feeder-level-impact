function [Pk, Edel] = schedule_s2b(arr, dep, Pmax, Ereq, u, E)
%SCHEDULE_S2B  Randomised staggered start (no communication needed).
%   Each charger draws a random delay so that, in expectation, it finishes just
%   before the driver's usual plug-out time:
%       slack_i = max(0, (dhat_i - margin) - arr_i - Ereq_i/Pmax_i)
%       ts_i    = arr_i + u_i * slack_i,     u_i ~ U(0,1)
%   with dhat_i the expected (usual) plug-out time of vehicle i. The driver is
%   assumed to know the usual plug-out time only up to E.S2b.depErr_h (the same
%   random error as in S4-FE), and a safety margin E.S2b.margin_h is kept.
%   u : n x 1 uniform numbers (sample_fleet.m, field uS2).
dhat = dep + E.S2b.depErrDraw;                         % usual plug-out known with error
slack = max(0, (dhat - E.S2b.margin_h) - arr - Ereq./Pmax);
ts = arr + u .* slack;
[Pk, Edel] = schedule_rule(ts, arr, dep, Pmax, Ereq, E);
end
