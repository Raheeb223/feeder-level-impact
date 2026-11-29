function G = simulate_garage_day(ctxG, d)
%SIMULATE_GARAGE_DAY  Garage-hotspot scenario for calendar day d of 2023.
%   One distribution transformer of rating S (kVA) with a pre-existing base
%   load whose annual peak equals preload x S (power factor E.gar.pfBase,
%   2023 national shape) and one garage with N vehicles (nested subsets of one
%   sampled fleet, common random numbers). For each S, preload, N, technology
%   and strategy the function returns daily metrics:
%     1 F_EQA (IEEE C57.91, with IEEE C57.110 harmonic losses)
%     2 maximum hot-spot temperature (degC)
%     3 maximum loading K (pu of rated current)
%     4 unserved charging energy (% of required)
%     5 95th percentile over the day of the IEEE 519 limit utilisation
%       at the transformer LV terminals (>1 = limit exceeded)
%     6 largest E3W-induced increase of the transformer voltage drop (pu)
%     7 95th percentile over the day of TDD (% of IL)
%   S4 minimises the square of the transformer load (local valley filling).
E = ctxG.E; T = E.T; dt = E.dt_h; g = E.gar;
rs = RandStream('mt19937ar', 'Seed', E.seed + 500000 + d);
Nmax = max(g.N);
E1 = E; E1.pens = 1;
F = sample_fleet(E1, Nmax, rs);
d2 = mod(d, 365) + 1;
hr = 12:36; ts = E.t0_h + (0:T-1)*dt;
m = interp1(hr, [ctxG.Dnorm(d, 13:24) ctxG.Dnorm(d2, 1:13)], ts);
Ta = interp1(hr, [ctxG.Tamb(d, 13:24) ctxG.Tamb(d2, 1:13)], ts);
sinB = sqrt(1 - g.pfBase^2);
nSz = numel(g.Skva); nPl = numel(g.preload); nN = numel(g.N);
nTe = numel(g.techs); nS = numel(E.strats);
G = nan(nSz, nPl, nN, nTe, nS, 7);
tr = E.tr; rT = 2*ctxG.cfg.trR; xT = 2*ctxG.cfg.trX;
for iN = 1:nN
    sel = F.rank <= g.N(iN);
    for jt = 1:nTe
        it = g.techs(jt); isLi = F.uTech(sel) < E.liShare(it);
        Pdc = (E.Pdc_LA(1) + diff(E.Pdc_LA)*F.uPdc(sel)).*~isLi + ...
              (E.Pdc_LI(1) + diff(E.Pdc_LI)*F.uPdc(sel)).*isLi;
        etaCh = E.etaCh_LA*~isLi + E.etaCh_LI*isLi;
        etaB  = E.etaBat_LA*~isLi + E.etaBat_LI*isLi;
        Pmax = Pdc ./ etaCh; Ereq = F.Edrive(sel) ./ (etaCh .* etaB);
        tanphi = tan(acos(E.DPF_LA))*(it == 1) + tan(acos(E.DPF_LI))*(it ~= 1);
        H = ctxG.harm.A; if it ~= 1, H = ctxG.harm.B; end
        arr = F.arr(sel); dep = F.dep(sel);
        for iSz = 1:nSz
            Sr = g.Skva(iSz);
            for iPl = 1:nPl
                Sb = g.preload(iPl) * Sr * m;                 % kVA
                Pb = g.pfBase * Sb; Qb = sinB * Sb;
                for is = 1:nS
                    if g.N(iN) == 0
                        Pk = zeros(0, T); Edel = zeros(0, 1);
                    else
                        switch E.strats{is}
                            case 'S1', [Pk, Edel] = schedule_rule(arr, arr, dep, Pmax, Ereq, E);
                            case 'S2', [Pk, Edel] = schedule_rule(arr + E.S2delay_h, arr, dep, Pmax, Ereq, E);
                            case 'S3'
                                tstart = arr;
                                inPeak = arr >= E.touPeak(1) & arr < E.touPeak(2);
                                tstart(inPeak) = E.touPeak(2);
                                [Pk, Edel] = schedule_rule(tstart, arr, dep, Pmax, Ereq, E);
                            case 'S4', [Pk, Edel] = schedule_s4_lp(arr, dep, Pmax, Ereq, Pb, E);
                        end
                    end
                    Pev = sum(Pk, 1); Qev = Pev * tanphi;
                    S = sqrt((Pb + Pev).^2 + (Qb + Qev).^2);
                    K = S / Sr;
                    nAct = sum(Pk > 1e-6, 1);
                    Sev = sqrt(Pev.^2 + Qev.^2);
                    if g.N(iN) > 0
                        R = interp_ratio(H, nAct);
                        Ir = R .* Sev ./ max(S, 1e-9); Ir(1,:) = 1;
                        [FHL, FHLS, thd] = harmonic_loss_factor(Ir, ctxG.harm.h);
                        Ih = R .* Sev / Sr;                       % pu of rated current
                    else
                        FHL = ones(1,T); FHLS = ones(1,T); thd = zeros(1,T); Ih = zeros(numel(ctxG.harm.h), T);
                    end
                    K2 = K.^2 .* (1 + thd.^2);
                    ellTO = K2 .* (1 + FHL*tr.PEC_R + FHLS*tr.POSL_R) / (1 + tr.PEC_R + tr.POSL_R);
                    ellH  = K2 .* (1 + FHL*tr.PEC_R) / (1 + tr.PEC_R);
                    [thH, FEQA] = transformer_thermal(ellTO, ellH, Ta, dt, tr);
                    IL = max(K);
                    [limTDD, ~, limh] = ieee519_limits((1/ctxG.zT)/IL, numel(ctxG.harm.h));
                    TDDt = 100*sqrt(sum(Ih(2:end,:).^2, 1)) / IL;
                    U = max(TDDt/limTDD, max(100*Ih(2:end,:)/IL ./ limh(2:end), [], 1));
                    dV = (rT*(Pb + Pev) + xT*(Qb + Qev))/Sr - (rT*Pb + xT*Qb)/Sr;
                    Er = sum(Ereq); un = 0; if Er > 0, un = 100*(Er - sum(Edel))/Er; end
                    G(iSz, iPl, iN, jt, is, :) = [FEQA, max(thH), max(K), un, ...
                        prctile(U, 95), max(dV), prctile(TDDt, 95)];
                end
            end
        end
    end
end
end

function R = interp_ratio(H, n)
nn = min(max(n, H.N(1)), H.N(end));
R = interp1(H.N, H.r', nn, 'linear')';
R(:, n == 0) = 0;
end
