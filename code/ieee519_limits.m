function [tdd, lim, limh] = ieee519_limits(r, H)
%IEEE519_LIMITS  IEEE 519-2022 Table 2 current-distortion limits (120 V - 69 kV).
%   r : short-circuit ratio Isc/IL.  H : highest harmonic order (default 50).
%   tdd  : TDD limit (% of IL)
%   lim  : odd-harmonic limits (% of IL) for h<11, 11<=h<17, 17<=h<23, 23<=h<35, 35<=h<=50
%   limh : H x 1 limit per harmonic order (even harmonics: 25 % of the odd limit
%          of the same range, as stated under Table 2); limh(1) = inf.
if nargin < 2, H = 50; end
T = [ 4.0  2.0  1.5  0.6 0.3  5.0
      7.0  3.5  2.5  1.0 0.5  8.0
     10.0  4.5  4.0  1.5 0.7 12.0
     12.0  5.5  5.0  2.0 1.0 15.0
     15.0  7.0  6.0  2.5 1.4 20.0];
row = find(r < [20 50 100 1000 inf], 1);
if isempty(row), row = 5; end              % r = inf or NaN (no load current)
lim = T(row, 1:5); tdd = T(row, 6);
limh = inf(H, 1);
for k = 2:H
    lk = lim(find(k < [11 17 23 35 51], 1));
    if mod(k, 2) == 0, lk = 0.25*lk; end
    limh(k) = lk;
end
end
