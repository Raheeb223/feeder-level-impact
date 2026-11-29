function [thH, FEQA, thTO] = transformer_thermal(ellTO, ellH, Tamb, dt_h, tr, nCycles)
%TRANSFORMER_THERMAL  IEEE C57.91-2011 Clause 7 top-oil / hot-spot model.
%   ellTO : nbus x T normalised load loss driving the top-oil rise
%           (= K^2 for sinusoidal currents, K = load current / rated current)
%   ellH  : nbus x T normalised winding loss driving the hot-spot rise
%           (= K^2 for sinusoidal currents; with harmonics the IEEE C57.110
%           harmonic loss factors are included, see harmonic_loss_factor.m)
%   Tamb  : 1 x T ambient temperature (degC)
%   The daily profile is repeated nCycles times (periodic steady state) and
%   the last cycle is returned.
%   Ultimate rises:
%     dTO_U = dTO_R * ((ellTO*R + 1)/(R + 1))^n            (C57.91 Eq. 13 form)
%     dH_U  = dH_R  * ellH^m                               (C57.91 Eq. 16 form)
%   First-order responses with time constants tauTO, tauW (exact discretisation).
%   Ageing acceleration factor: F_AA = exp(15000/383 - 15000/(theta_H + 273)).
if nargin < 6, nCycles = 3; end
[nb, T] = size(ellTO);
dTOU = tr.dTO_R * ((ellTO*tr.R + 1)/(tr.R + 1)).^tr.n;
dHU  = tr.dH_R * max(ellH, 0).^tr.m;
aTO = exp(-dt_h/tr.tauTO_h); aW = exp(-dt_h/tr.tauW_h);
dTO = dTOU(:,1); dH = dHU(:,1);
thH = zeros(nb, T); thTO = zeros(nb, T);
for c = 1:nCycles
    for k = 1:T
        dTO = dTOU(:,k) + (dTO - dTOU(:,k))*aTO;
        dH  = dHU(:,k)  + (dH  - dHU(:,k))*aW;
        if c == nCycles
            thTO(:,k) = Tamb(k) + dTO;
            thH(:,k) = thTO(:,k) + dH;
        end
    end
end
FAA = exp(15000/383 - 15000./(thH + 273));
FEQA = mean(FAA, 2);
end
