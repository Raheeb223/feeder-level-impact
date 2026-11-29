function [M, prof, vstat] = simulate_day(ctx, k)
%SIMULATE_DAY  One Monte Carlo day: all penetration x technology x strategy cases.
%   ctx : context struct prepared by mc_context.m
%   k   : Monte Carlo day index (sets the random stream -> reproducible)
%   M   : nPen x nTech x nStrat x nMetric array (see mc_metric_names.m)
%   prof: struct of profile arrays (summed over days by the caller)
%   vstat: per-vehicle statistics at 100 % penetration
E = ctx.E; net = ctx.net; T = E.T; dt = E.dt_h;
rs = RandStream('mt19937ar', 'Seed', E.seed + k);
d = ctx.dayPool(randi(rs, numel(ctx.dayPool)));
F = sample_fleet(E, ctx.N100, rs);
F.arr = F.arr + ctx.arrShift;                                 % sensitivity only (plug-in time)
F.dep = F.dep + ctx.depShift;                                 % energy-calibrated long-window case
% base load and ambient temperature over 12:00 (day d) -> 12:00 (day d+1)
d2 = mod(d, 365) + 1;
hr = 12:36;
mH = [ctx.Dnorm(d, 13:24) ctx.Dnorm(d2, 1:13)];
tH = [ctx.Tamb(d, 13:24) ctx.Tamb(d2, 1:13)];
ts = E.t0_h + (0:T-1)*dt;
m = interp1(hr, mH, ts);
Ta = interp1(hr, tH, ts) + ctx.tempOffset;
Pb = net.P * m; Qb = net.Q * m;                               % 33 x T
Bkw = sum(Pb, 1);
% forecast errors for S2b / S4-FE (own stream: the fleet draws are unchanged)
rsFE = RandStream('mt19937ar', 'Seed', E.seed + 900000 + k);
epsD = E.depErr_h * rsFE.randn(F.n, 1);
epsE = E.S4FE.energyErr * rsFE.randn(F.n, 1);
epsB = E.S4FE.baseErr * rsFE.randn(1, T);
% same day without E3Ws (reference for voltage-change metrics)
lf0 = loadflow_bfs(net, Pb, Qb, ctx.Vsub);
V0 = abs(lf0.V);
vmin0 = min(V0(2:end,:), [], 'all');
nP = numel(E.pens); nTe = numel(E.techs); nS = numel(E.strats);
names = mc_metric_names(); nM = numel(names);
nKr = numel(ctx.krGrid);
M = nan(nP, nTe, nS, nM);
prof.Pev = zeros(nP, nTe, nS, T); prof.Phead = prof.Pev; prof.VminT = prof.Pev;
prof.thHref = prof.Pev; prof.Kref = prof.Pev;
prof.Vheat = zeros(nTe, nS, net.nbus, T);
prof.Vheat0 = V0;
prof.Vprof = zeros(nP, nTe, nS, net.nbus);
prof.FEQAbus = zeros(nP, nTe, nS, net.nbus - 1);              % daily F_EQA of every transformer
prof.FEQAkr = zeros(nP, nTe, nS, nKr);                        % ref. transformer vs rating ratio
prof.Pbase = Bkw;
prof.Ta = Ta;
vstat = struct('EreqLA', nan, 'EreqLI', nan, 'tchLA', nan, 'tchLI', nan, 'day', d);
ref = ctx.refBus;
r = ref - 1;
kr2 = (ctx.krGrid(:) / ctx.Srated(ref) .* sqrt(ctx.net.P(ref)^2 + ctx.net.Q(ref)^2)).^2;  % (S_r,k / S_r)^2
for ip = ctx.ipList
    sel = F.rank <= round(E.pens(ip) * F.Nbus100);
    nsel = sum(sel);
    bus = F.bus(sel);
    Abus = sparse(bus, 1:nsel, 1, net.nbus, nsel);
    for it = ctx.itList
        isLi = F.uTech(sel) < E.liShare(it);
        Pdc = (E.Pdc_LA(1) + diff(E.Pdc_LA)*F.uPdc(sel)).*~isLi + ...
              (E.Pdc_LI(1) + diff(E.Pdc_LI)*F.uPdc(sel)).*isLi;
        etaCh = E.etaCh_LA*~isLi + E.etaCh_LI*isLi;
        etaB  = E.etaBat_LA*~isLi + E.etaBat_LI*isLi;
        Pmax = ctx.Pscale * Pdc ./ etaCh;                     % kW grid side
        Ereq = F.Edrive(sel) ./ (etaCh .* etaB);              % kWh grid side
        tanphi = tan(acos(E.DPF_LA))*~isLi + tan(acos(E.DPF_LI))*isLi;
        arr = F.arr(sel); dep = F.dep(sel);
        DoDs = F.DoD(sel);
        PmaxLP = Pmax;                                    % cap used by the LP strategies
        if ctx.useTaper && any(~isLi)                    % average tapered power (LP cap)
            [~, ~, tF] = schedule_taper(arr(~isLi), arr(~isLi), arr(~isLi) + 48, Pmax(~isLi), Ereq(~isLi), DoDs(~isLi), E, ctx.tap);
            PmaxLP(~isLi) = min(Pmax(~isLi), Ereq(~isLi) ./ max(tF, E.dt_h));
        end
        rule = @(tst) rule_sched(tst, arr, dep, Pmax, Ereq, DoDs, isLi, E, ctx);
        if E.pens(ip) == 1 && it == 1
            vstat.EreqLA = mean(Ereq); vstat.tchLA = mean(Ereq./Pmax);
            if ctx.useTaper && any(~isLi), vstat.tchLA = mean(tF); end   % tapered full-charge duration
        end
        if E.pens(ip) == 1 && it == nTe, vstat.EreqLI = mean(Ereq); vstat.tchLI = mean(Ereq./Pmax); end
        for is = ctx.isList
            if nsel == 0
                Pk = zeros(0, T); Edel = zeros(0,1);
            else
                switch E.strats{is}
                    case 'S1', [Pk, Edel] = rule(arr);
                    case 'S2', [Pk, Edel] = rule(arr + E.S2delay_h);
                    case 'S2b'
                        dhat = dep + epsD(sel);
                        slack = max(0, (dhat - E.S2b.margin_h) - arr - Ereq./PmaxLP);
                        [Pk, Edel] = rule(arr + F.uS2(sel) .* slack);
                    case 'S3'
                        tstart = arr;
                        inPeak = arr >= E.touPeak(1) & arr < E.touPeak(2);
                        tstart(inPeak) = E.touPeak(2);
                        [Pk, Edel] = rule(tstart);
                    case 'S4', [Pk, Edel] = schedule_s4_lp(arr, dep, PmaxLP, Ereq, Bkw, E);
                    case 'S4FE', [Pk, Edel] = schedule_s4_fe(arr, dep, PmaxLP, Ereq, Bkw, epsD(sel), epsE(sel), epsB, E);
                    case 'S5', [Pk, Edel] = schedule_s5_lp(arr, dep, PmaxLP, Ereq, bus, Pb, ctx.Srated, E);
                end
            end
            % charger reactive power from the displacement power factor is included
            Pev = full(Abus * Pk);  Qev = full(Abus * (Pk .* tanphi));
            P = Pb + Pev; Q = Qb + Qev;
            lf = loadflow_bfs(net, P, Q, ctx.Vsub);
            Vm = abs(lf.V);
            % ---- feeder metrics
            [vminT, ~] = min(Vm(2:end,:), [], 1);
            [vmin, tmin] = min(vminT);
            dVmax = max(V0(2:end,:) - Vm(2:end,:), [], 'all');   % largest E3W-induced drop
            % ---- transformer ageing at every load point (sinusoidal currents)
            S = sqrt(P(2:end,:).^2 + Q(2:end,:).^2);              % kVA
            Kpu = S ./ (Vm(2:end,:) .* ctx.Srated(2:end));        % current in pu of rated
            [thH, FEQA] = transformer_thermal(Kpu.^2, Kpu.^2, Ta, dt, ctx.trP);
            [thHmax, ~] = max(thH, [], 2);
            % ---- harmonic feedback at the reference bus (IEEE C57.110)
            FEQAh = nan; thHh = nan; TDD95 = 0; U95 = 0; IscIL = nan;
            ellTO = Kpu(r,:).^2; ellH = ellTO;                    % sinusoidal default
            if ctx.useHarm && nsel > 0
                onRef = bus == ref;
                PkR = Pk(onRef, :);
                liR = isLi(onRef);
                nLA = sum(PkR(~liR,:) > 1e-6, 1); nLI = sum(PkR(liR,:) > 1e-6, 1);
                SLA = sqrt(sum(PkR(~liR,:),1).^2 + sum(PkR(~liR,:).*tanphi(onRef(:) & ~isLi(:)),1).^2);
                SLI = sqrt(sum(PkR(liR,:),1).^2 + sum(PkR(liR,:).*tanphi(onRef(:) & isLi(:)),1).^2);
                rA = interp_ratio(ctx.harm.A, nLA); rB = interp_ratio(ctx.harm.B, nLI);
                % harmonic currents of the TOTAL transformer current (chargers + linear
                % base load), in pu of the total fundamental current
                Iratio = (rA .* SLA + rB .* SLI) ./ max(S(r,:), 1e-9);   % H x T, row1 overwritten
                Iratio(1,:) = 1;
                [FHL, FHLS, thd] = harmonic_loss_factor(Iratio, ctx.harm.h);
                K2 = Kpu(r,:).^2 .* (1 + thd.^2);
                tr = ctx.trP;
                ellTO = K2 .* (1 + FHL*tr.PEC_R + FHLS*tr.POSL_R) / (1 + tr.PEC_R + tr.POSL_R);
                ellH  = K2 .* (1 + FHL*tr.PEC_R) / (1 + tr.PEC_R);
                [thHr, FEQAh] = transformer_thermal(ellTO, ellH, Ta, dt, ctx.trP);
                thHh = max(thHr);
                % ---- IEEE 519 at the transformer LV terminals (PCC shared with other customers)
                Ih = (rA .* SLA + rB .* SLI) ./ (Vm(ref,:) * ctx.Srated(ref));  % pu of rated current
                IL = max(Kpu(r,:));                                % maximum-demand current (pu)
                IscIL = (1/ctx.zT) / IL;
                [limTDD, ~, limh] = ieee519_limits(IscIL, numel(ctx.harm.h));
                TDDt = 100*sqrt(sum(Ih(2:end,:).^2, 1)) / IL;      % % of IL
                Uind = max(100*Ih(2:end,:)/IL ./ limh(2:end), [], 1);
                U = max(TDDt/limTDD, Uind);                        % limit utilisation (>1 = violation)
                TDD95 = prctile(TDDt, 95); U95 = prctile(U, 95);
            end
            FEQAref = FEQA(r); if ~isnan(FEQAh), FEQAref = FEQAh; end
            FEQAbus = FEQA; FEQAbus(r) = FEQAref;
            % ---- reference transformer ageing versus rating ratio (exact: the rating
            % does not enter the load flow); harmonic losses included when available
            [~, FEQAkr] = transformer_thermal(ellTO ./ kr2, ellH ./ kr2, Ta, dt, ctx.trP);
            % ---- low-voltage voltage at the reference garage: MV bus voltage minus the
            % transformer drop and the drop on the LV service line (E3W load only)
            PevR = Pev(ref, :); QevR = Qev(ref, :);
            dTr = (ctx.rT*P(ref,:) + ctx.xT*Q(ref,:)) / ctx.Srated(ref);
            dTr0 = (ctx.rT*Pb(ref,:) + ctx.xT*Qb(ref,:)) / ctx.Srated(ref);
            dLV = (ctx.Rlv*PevR + ctx.Xlv*QevR) * 1e3 / (1e3*E.lv.V_kV)^2;
            vLV = Vm(ref,:) - dTr - dLV; vLV0 = V0(ref,:) - dTr0;
            Ered = sum(Ereq); Edl = sum(Edel);
            pevTot = sum(Pev, 1);
            nActRef = 0;
            if nsel > 0, nActRef = max(sum(Pk(bus == ref, :) > 1e-6, 1)); end
            M(ip, it, is, :) = [vmin, 100*mean(vminT < E.Vlimit), ...
                100*mean(Vm(2:end,:) < E.Vlimit, 'all'), max(lf.PheadkW), ...
                sum(lf.PlosskW)*dt, mean(lf.PheadkW)/max(lf.PheadkW), ...
                max(thHmax), max(FEQA), mean(FEQA), Ered - Edl, Edl, max(pevTot), ...
                FEQA(r), thHmax(r), Ered, nActRef, FEQAh, thHh, ...
                100*(Ered - Edl)/max(Ered, eps), ts(tmin), max(Kpu(r,:)), Vm(18, tmin), ...
                dVmax, vmin0 - vmin, TDD95, U95, IscIL, max(FEQAbus), vmin0, ...
                max(lf0.PheadkW), sum(lf0.PlosskW)*dt, min(vLV), max(vLV0 - vLV)];
            prof.Pev(ip, it, is, :) = pevTot;
            prof.Phead(ip, it, is, :) = lf.PheadkW;
            prof.VminT(ip, it, is, :) = vminT;
            prof.thHref(ip, it, is, :) = thH(r, :);
            prof.Kref(ip, it, is, :) = Kpu(r, :);
            prof.Vprof(ip, it, is, :) = Vm(:, tmin);
            prof.FEQAbus(ip, it, is, :) = FEQAbus;
            prof.FEQAkr(ip, it, is, :) = FEQAkr;
            if E.pens(ip) == 1, prof.Vheat(it, is, :, :) = Vm; end
        end
    end
end
end

function [Pk, Edel] = rule_sched(tst, arr, dep, Pmax, Ereq, DoD, isLi, E, ctx)
%RULE_SCHED  Rule-based charging from start times tst; lead-acid vehicles follow
%   the charging taper when ctx.useTaper is set (sensitivity case).
if ~ctx.useTaper || all(isLi)
    [Pk, Edel] = schedule_rule(tst, arr, dep, Pmax, Ereq, E);
    return
end
Pk = zeros(numel(arr), E.T); Edel = zeros(numel(arr), 1);
la = ~isLi;
[Pk(la,:), Edel(la)] = schedule_taper(tst(la), arr(la), dep(la), Pmax(la), Ereq(la), DoD(la), E, ctx.tap);
if any(isLi)
    [Pk(isLi,:), Edel(isLi)] = schedule_rule(tst(isLi), arr(isLi), dep(isLi), Pmax(isLi), Ereq(isLi), E);
end
end

function R = interp_ratio(H, n)
%INTERP_RATIO  Per-charger harmonic ratio r_h(N) interpolated in N (clamped).
%   H.N (1 x J), H.r (Hh x J) with r(1,:) = 1. n : 1 x T active chargers.
nn = min(max(n, H.N(1)), H.N(end));
R = interp1(H.N, H.r', nn, 'linear')';     % Hh x T
R(:, n == 0) = 0;
end
