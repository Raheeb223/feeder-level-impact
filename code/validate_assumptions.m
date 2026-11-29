function V = validate_assumptions(root)
%VALIDATE_ASSUMPTIONS  Plausibility checks of the parameters labelled ASSUMPTION.
%   Each check compares an assumed parameter, or a model output that follows from
%   it, with independent evidence: the field values of the CPD survey (CPD2025),
%   the recorded 2023 demand (PGCB) and census (BBS), conductor physics, the
%   IEEE C57.91 reference point, or the Monte Carlo model itself. Parameters that
%   cannot be checked against data are judged by their Sobol total indices.
%   Outputs: results/assumption_checks.mat (struct V) and assumption_checks.csv.
%   Geometric inputs of the conductor check are generic values stated below.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
rd = fullfile(root, 'results');
E = apply_pq_to_params(root, ev_parameters());
B = load(fullfile(root, 'data', 'base_profiles.mat'));

%% (1) charger grid power vs field energy / charging time (CPD2025)
V.PgridLA = mean(E.Pdc_LA) / E.etaCh_LA;                    % kW, mean grid power
V.PgridLAlo = E.Pdc_LA(1) / E.etaCh_LA; V.PgridLAhi = E.Pdc_LA(2) / E.etaCh_LA;
V.PfieldLo = min(E.Efield_kWh) / 12; V.PfieldHi = max(E.Efield_kWh) / 10;   % 10-12 kWh in 10-12 h

%% (2) plug-in time: share of vehicles plugged in after 21:00 (CPD2025: "mostly after 9 PM")
a = E.arr; Z = @(x) normcdf((x - a(1)) / a(2));
V.shareAfter21 = (Z(a(4)) - Z(21)) / (Z(a(4)) - Z(a(3)));

%% (3) energy and duration vs field values
VS = readtable(fullfile(rd, 'mc_vehicle_stats.csv'));
V.EreqLA = mean(VS.EreqLA_kWh); V.TchLA = mean(VS.tChargeLA_h);
VC = readtable(fullfile(rd, 'mc_vehicle_stats_ecal.csv'));
V.EreqCal = mean(VC.EreqLA_kWh, 'omitnan'); V.TchCal = mean(VC.tChargeLA_h, 'omitnan');

%% (4) household demand: national peak per household and vehicles per kW of peak
V.peakPerHH = B.info.peakMW * 1e3 / E.nHH_BD;               % kW per household (all sectors)
V.vehPerKWmodel = (E.nE3W_BD / E.nHH_BD) / E.PhhPeak_kW;    % vehicles per kW of bus peak, alpha = 100 %
V.vehPerKWnat = E.nE3W_BD / (B.info.peakMW * 1e3);          % national vehicles per kW of peak
V.alphaPerKW = 100 * V.vehPerKWmodel / V.vehPerKWnat;        % alpha = 100 % on a per-kW basis (%)

%% (5) de-embedding: residual demand must stay positive at every hour (f = 1)
DE = load(fullfile(root, 'data', 'base_profiles_deembedded.mat')); DE = DE.DE;
Pnat24 = E.nE3W_BD * DE.pVeh24 / 1000;                       % MW by clock hour
R = (B.D - Pnat24) ./ B.D;                                    % 365 x 24
[V.minResidual, iMin] = min(R(:)); [~, V.minResidualHour] = ind2sub(size(R), iMin);
V.minResidualHour = V.minResidualHour - 1;
Rh = (B.D - 0.5 * Pnat24) ./ B.D; V.minResidualHalf = min(Rh(:));   % f = 50 %
V.shareHoursBelowHalf = mean(R(:) < 0.5);                    % f = 1: hours with residual < 50 %

%% (6) night-time loading of the reference transformer vs the PQ-model base load
M = load(fullfile(rd, 'mc_results.mat'), 'prof', 'E');
ip0 = find(M.E.pens == 0, 1); ts = M.E.t0_h + (0:M.E.T-1) * M.E.dt_h;
V.winStart = 22; V.winEnd = 26;                               % 22:00-02:00 (main charging hours)
night = ts >= V.winStart & ts < V.winEnd;
K0 = squeeze(M.prof.Kref(ip0, 1, 1, :))';
V.Knight = mean(K0(night)); V.KnightMax = max(K0(night));
V.PQbaseFrac = pq_config([]).loadFrac;

%% (7) LV line 0.32 + j0.08 ohm/km: 95 mm2 aluminium conductor
rho20 = 0.028264; alphaAl = 0.00403;                          % ohm mm2/m, 1/K (aluminium)
V.Tlo = 20; V.Thi = 70;                                       % conductor temperatures (C)
A = 95; V.R20 = rho20 / A * 1e3; V.R70 = V.R20 * (1 + alphaAl * (V.Thi - V.Tlo));   % ohm/km
r = sqrt(A / pi) * 1e-3; gmr = 0.7788 * r;                    % equivalent solid conductor
w = 2 * pi * 50;
Xkm = @(D) w * 2e-7 * log(D / gmr) * 1e3;
V.tIns = 1.7e-3;                                              % m, insulation of a bundled conductor
V.Dabc = 2 * (r + V.tIns); V.Xabc = Xkm(V.Dabc);              % conductors in contact (aerial bundled cable)
V.Dopen = 0.30; V.Xopen = Xkm(V.Dopen);                       % open-wire spacing 0.3 m
V.Rlv = E.lv.r_ohm_km; V.Xlv = E.lv.x_ohm_km;

%% (8) behavioural parameters that cannot be checked: Sobol total indices
SB = readtable(fullfile(rd, 'sobol.csv'), 'TextType', 'char');
grp = {'Plug-out time shift (h)', 'Mean daily DoD (-)', 'Lead-acid charge efficiency', 'Ambient offset (K)'};
sel = ismember(SB.Parameter, grp);
V.STmaxAgePeak = max(SB.ST(sel & ismember(SB.Output, {'Ageing_h', 'Peak_kW'})));
V.STmaxUns = max(SB.ST(sel & strcmp(SB.Output, 'Unserved_pct')));
V.STrating = SB.ST(strcmp(SB.Parameter, 'Transformer rating ratio') & strcmp(SB.Output, 'Ageing_h'));
V.SThh = SB.ST(strcmp(SB.Parameter, 'Household demand (kW)') & strcmp(SB.Output, 'Peak_kW'));

save(fullfile(rd, 'assumption_checks.mat'), 'V');
fn = fieldnames(V); vals = struct2cell(V);
writetable(table(fn, cell2mat(vals), 'VariableNames', {'Quantity', 'Value'}), fullfile(rd, 'assumption_checks.csv'));
fprintf('Assumption checks: Pgrid %.2f kW (field %.2f-%.2f); after 21:00 %.0f %%; %.2f kW/hh; alpha per kW %.0f %%;\n', ...
    V.PgridLA, V.PfieldLo, V.PfieldHi, 100*V.shareAfter21, V.peakPerHH, V.alphaPerKW);
fprintf('  min residual %.0f %% (h %d); K night %.2f (max %.2f) vs %.2f; R %.3f-%.3f, X abc %.3f open %.3f\n', ...
    100*V.minResidual, V.minResidualHour, V.Knight, V.KnightMax, V.PQbaseFrac, V.R20, V.R70, V.Xabc, V.Xopen);
end
