function M = pq_metrics(out, cfg, info)
%PQ_METRICS  Harmonic / power-quality indices from a charger-cluster run.
%   Uses the last cfg.Twin seconds (integer number of 50 Hz cycles).
Ts = cfg.Ts; nwin = round(cfg.Twin/Ts);
get = @(name) double(out.get(name));
sl = @(x) x(end-nwin+1:end);
ig = [sl(get('iga')) sl(get('igb')) sl(get('igc'))];
in = -sl(get('ign'));
vl = [sl(get('va')) sl(get('vb')) sl(get('vc'))];
it = [sl(get('ita')) sl(get('itb')) sl(get('itc'))];
try, ich = sl(get('ich1')); catch, ich = zeros(nwin, 1); end   % no charger 1 (N = 0)
H = 50;                                   % up to 50th harmonic
spec = @(x) local_spectrum(x, nwin, cfg.f, Ts, H);
[Ig, Igph] = spec(ig); [Vl, Vlph] = spec(vl); [It, Itph] = spec(it); In = spec(in); [Ich, Ichph] = spec(ich);
M.Itph = Itph; M.Ichph = Ichph;
M.h = (1:H)';
M.Ig = Ig; M.Vl = Vl; M.It = It; M.In = In; M.Ich = Ich;   % amplitude (peak) per harmonic
thd = @(A) sqrt(sum(A(2:end,:).^2, 1)) ./ A(1,:);
M.THDi_phase = 100*thd(Ig);              % % per phase (garage feeder)
M.THDi = mean(M.THDi_phase);
M.THDv_phase = 100*thd(Vl);
M.THDv = max(M.THDv_phase);
M.THDi_ch1 = 100*thd(Ich);
M.Ich_rms_h = Ich / sqrt(2);               % charger-1 harmonic currents, A rms
M.THDi_tr = 100*mean(thd(It));
M.Ih_pct = 100*mean(Ig ./ Ig(1,:), 2);   % individual harmonics, % of fundamental
M.Vh_pct = 100*max(Vl ./ Vl(1,:), [], 2);
% power factor of the garage feeder (true PF and displacement PF)
P = mean(sum(vl .* ig, 2));
S = sum(rms(vl) .* rms(ig));
M.PF = P / S;
dphi = Vlph(1,:) - Igph(1,:);
M.DPF = mean(cos(dphi));
M.Pgarage_kW = P/1e3;
M.Irms_phase = rms(ig);
M.Ineutral_rms = rms(in);
M.In_over_Iph = M.Ineutral_rms / mean(M.Irms_phase);
M.In_triplen_share = sqrt(sum(In([3 9 15 21 27 33 39 45]).^2)) / sqrt(sum(In.^2));
M.Ich1_rms = rms(ich);
% charger efficiency (grid -> battery EMF), charger A: from logged DC currents
if info.type == 'A'
    Pbat = 0;
    for i = 1:info.N
        if isfield(info, 'tyi') && info.tyi(i) ~= 'A'
            Pbat = Pbat + info.Pdc(i);            % type-C charger: DC power as sized
            continue
        end
        idc = sl(get(sprintf('idc%02d', i)));
        % power at the battery terminals = EMF power + internal-resistance loss
        Pbat = Pbat + info.E(i) * mean(idc) + cfg.chA.Rint * mean(idc.^2);
    end
    M.Pbat_kW = Pbat/1e3;
else
    M.Pbat_kW = sum(info.Pdc)/1e3;          % averaged PFC model: P_out imposed
end
M.eta = M.Pbat_kW / M.Pgarage_kW;
% IEEE 519-2022 evaluation at the PCC (garage service point)
Zsrc = (415^2/cfg.Ssc) * (1 + 1j*cfg.XR)/sqrt(1 + cfg.XR^2);
Ztr  = (2*cfg.trR + 1j*2*cfg.trX) * 415^2/cfg.Str;
Zc   = cfg.Rcable + 1j*2*pi*cfg.f*cfg.Lcable;
M.Isc = (415/sqrt(3)) / abs(Zsrc + Ztr + Zc);           % A rms
M.IL = mean(Ig(1,:))/sqrt(2);                           % A rms (max-demand fundamental)
M.IscIL = M.Isc / M.IL;
[M.lim_TDD, M.lim_h] = ieee519_limits(M.IscIL);   % code/ieee519_limits.m
M.TDD = M.THDi;                                         % IL = rated (full charging) demand
M.Ih_pct_of_IL = 100*mean(Ig ./ (sqrt(2)*M.IL), 2);
odd = mod(M.h,2)==1 & M.h>1; even = mod(M.h,2)==0;
limh = zeros(H,1);
for k = 2:H
    lk = M.lim_h(find(k < [11 17 23 35 51], 1));
    if even(k), lk = 0.25*lk; end
    limh(k) = lk;
end
M.lim_individual = limh;
M.n_violating_h = sum(M.Ih_pct_of_IL(2:end) > limh(2:end));
M.TDD_violation = M.TDD > M.lim_TDD;
M.THDv_limit = 8.0; M.Vh_limit = 5.0;                   % IEEE 519-2022, V <= 1 kV
% per-charger harmonic current (A peak, phase average) for ageing feedback
M.Ih_per_charger = mean(Ig, 2) / (info.N/3);
M.N = info.N; M.type = info.type;
% waveforms for plotting (last 2 cycles)
n2 = round(0.04/Ts);
M.wave.t = (0:n2-1)'*Ts; M.wave.ig = ig(end-n2+1:end,:); M.wave.in = in(end-n2+1:end);
M.wave.va = vl(end-n2+1:end,1); M.wave.ich = ich(end-n2+1:end);
end

function [A, ph] = local_spectrum(x, n, f, Ts, H)
X = fft(x - mean(x,1)) / n;
cyc = round(n*Ts*f);                      % number of cycles in window
idx = (1:H)*cyc + 1;
A = 2*abs(X(idx,:));
ph = angle(X(idx,:));
end
