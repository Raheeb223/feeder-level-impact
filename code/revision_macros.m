function revision_macros(root, add)
%REVISION_MACROS  Macros for the revision R1 analyses (called by make_macros).
%   add(name, value, fmt) appends one \newcommand.
rd = fullfile(root, 'results');
E = ev_parameters();
r3 = @(x) round(x/1e3, 3);
hh = @(h) sprintf('%02d:00', h);

%% P0.2 embedded E3W load
ES = readtable(fullfile(rd, 'embedded_share.csv'), 'TextType', 'char');
add('EmbShareModel', ES.Share_of_2023_national_energy_pct(1), '%.0f');
add('EmbShareTen', ES.Share_of_2023_national_energy_pct(2), '%.0f');
add('EmbShareTwelve', ES.Share_of_2023_national_energy_pct(3), '%.0f');
add('EmbEnergyModel', ES.kWh_per_vehicle_day(1), '%.2f');
D = load(fullfile(root, 'data', 'base_profiles_deembedded.mat')); DE = D.DE;
B = load(fullfile(root, 'data', 'base_profiles.mat'), 'info');
add('EmbNatPeakMW', DE.PnatPeakMW, '%.0f');
add('EmbNatPeakPct', 100*DE.PnatPeakMW / B.info.peakMW, '%.0f');
add('PeakHourSummerOrig', hh(DE.peakHourSummerOrig));
add('PeakHourSummerDeFifty', hh(DE.peakHourSummer(1)));
add('PeakHourSummerDeHundred', hh(DE.peakHourSummer(2)));
add('PeakHourAllOrig', hh(DE.peakHourOrig));
add('PeakHourAllDeHundred', hh(DE.peakHour(2)));
add('DeFracLo', 100*E.deembedFrac(1), '%.0f'); add('DeFracHi', 100*E.deembedFrac(2), '%.0f');

%% main cases on de-embedded shapes and energy-calibrated fleets (lead-acid, 100 %)
tags = {'_de100', '_de50', '_ecal', '_ecalL'};
nmT = {'DeH', 'DeF', 'Cal', 'CalL'};
SN = {'One', 'Two', 'Three', 'Four'};
for k = 1:numel(tags)
    S = readtable(fullfile(rd, ['mc_summary' tags{k} '.csv']), 'TextType', 'char');
    g = @(pen, st, col) S.(col)(S.Penetration_pct == pen & strcmp(S.Technology, 'LA') & strcmp(S.Strategy, st));
    pb = r3(g(0, 'S1', 'Ppeak_kW_mean'));
    ab = round(g(0, 'S1', 'AgeingHoursPerYear_ref'));
    add(['BasePeak' nmT{k}], pb, '%.3f');
    add(['BaseAgeing' nmT{k}], ab, '%.0f');
    add(['BaseLoss' nmT{k}], g(0, 'S1', 'Eloss_kWh_mean'), '%.0f');
    add(['LossInc' SN{1} nmT{k}], 100*(round(g(100, 'S1', 'Eloss_kWh_mean'))/round(g(0, 'S1', 'Eloss_kWh_mean')) - 1), '%.1f');
    p = zeros(1, 4);
    for is = 1:4
        st = ['S' num2str(is)]; sf = [SN{is} nmT{k}];
        p(is) = r3(g(100, st, 'Ppeak_kW_mean'));
        add(['Peak' sf], p(is), '%.3f');
        pf = '%.1f'; if startsWith(nmT{k}, 'De'), pf = '%.2f'; end
        add(['PeakInc' sf], 100*(p(is)/pb - 1), pf);
        a = round(g(100, st, 'AgeingHoursPerYear_ref_harm'));
        add(['Ageing' sf], a, '%.0f');
        add(['AgeingInc' sf], 100*(a/ab - 1), '%.0f');
        add(['Life' sf], g(100, st, 'LifeYears_ref_harm'), '%.0f');
        add(['Unserved' sf], g(100, st, 'pctUnserved_mean'), '%.1f');
        add(['Loss' sf], g(100, st, 'Eloss_kWh_mean'), '%.0f');
        add(['DVmax' sf], 100*g(100, st, 'dVmax_pu_mean'), '%.2f');
    end
    add(['PeakCutFour' nmT{k}], 100*(p(1) - p(4))/(p(1) - pb), '%.0f');
    add(['PeakDiffThreeOne' nmT{k}], 1000*(p(3) - p(1)), '%.0f');    % kW
    VS = readtable(fullfile(rd, ['mc_vehicle_stats' tags{k} '.csv']));
    add(['Ereq' nmT{k}], mean(VS.EreqLA_kWh, 'omitnan'), '%.2f');
    add(['Tch' nmT{k}], mean(VS.tChargeLA_h, 'omitnan'), '%.1f');
end
% de-embedded study: Li-ion and mixed fleets for completeness
S = readtable(fullfile(rd, 'mc_summary_de100.csv'), 'TextType', 'char');
g = @(pen, te, st, col) S.(col)(S.Penetration_pct == pen & strcmp(S.Technology, te) & strcmp(S.Strategy, st));
add('PeakIncOneLIDeH', 100*(r3(g(100, 'LI', 'S1', 'Ppeak_kW_mean'))/r3(g(0, 'LI', 'S1', 'Ppeak_kW_mean')) - 1), '%.1f');
add('PeakIncFourLIDeH', 100*(r3(g(100, 'LI', 'S4', 'Ppeak_kW_mean'))/r3(g(0, 'LI', 'S1', 'Ppeak_kW_mean')) - 1), '%.1f');
add('CalDoD', E.cal.DoD(1), '%.2f');
add('CalDepShift', E.cal.depShiftLong, '%.1f');

%% P0.4 hosting capacity: feeder
HF = readtable(fullfile(rd, 'hosting_feeder.csv'), 'TextType', 'char');
lim = containers.Map({'voltage', 'thermal', 'harmonics', 'none'}, {'V', 'T', 'H', '--'});
rows = {};
for te = {'LA', 'LI'}
    for is = 1:4
        q = HF(strcmp(HF.Technology, te{1}) & strcmp(HF.Strategy, ['S' num2str(is)]), :);
        f = @(v, fl) [fl sprintf('%.0f', v)];
        add(['HostFeeder' SN{is} te{1}], f(q.HC_pct, ternary(strcmp(q.BindingLimit{1}, 'none'), '$>$', '')));
        add(['HostFeederLim' SN{is} te{1}], lim(q.BindingLimit{1}));
        add(['HostFeederTh' SN{is} te{1}], f(q.HC_thermal_pct, fx(q.flagT)));
        add(['HostFeederV' SN{is} te{1}], f(q.HC_voltage_pct, fx(q.flagV)));
        add(['HostFeederH' SN{is} te{1}], f(q.HC_harmonic_pct, fx(q.flagH)));
        rows{end+1} = sprintf('%s & S%d & %s & %s & %s & %s & %s \\\\', te{1}, is, ...
            f(q.HC_voltage_pct, fx(q.flagV)), f(q.HC_thermal_pct, fx(q.flagT)), f(q.HC_harmonic_pct, fx(q.flagH)), ...
            f(q.HC_pct, ternary(strcmp(q.BindingLimit{1}, 'none'), '$>$', '')), lim(q.BindingLimit{1})); %#ok<AGROW>
    end
end
add('HostFeederRows', strjoin(rows, ' '));
add('HostMaxPct', 100*max(E.host.pens), '%.0f');
add('HostNMC', E.host.nMC, '%d');
add('HostDVlim', 100*E.host.dVlim, '%.0f');

%% P0.4 hosting capacity: garage hotspot
HG = readtable(fullfile(rd, 'hosting_garage.csv'), 'TextType', 'char');
rows = {};
for Sk = E.gar.Skva
    for pl = E.gar.preload
        c = {};
        for te = {'LA', 'LI'}
            for is = [1 4]
                q = HG(HG.S_kVA == Sk & abs(HG.Preload - pl) < 1e-9 & strcmp(HG.Technology, te{1}) ...
                    & strcmp(HG.Strategy, ['S' num2str(is)]), :);
                c{end+1} = sprintf('%s%.0f (%s)', ternary(strcmp(q.BindingLimit{1}, 'none'), '$>$', ''), ...
                    q.HC_N, lim(q.BindingLimit{1})); %#ok<AGROW>
                if pl == 1.0
                    add(sprintf('Gar%s%s%s', te{1}, SN{is}, kvaw(Sk)), sprintf('%s%.0f', ...
                        ternary(strcmp(q.BindingLimit{1}, 'none'), '$>$', ''), q.HC_N));
                    add(sprintf('GarTh%s%s%s', te{1}, SN{is}, kvaw(Sk)), q.HC_thermal_N, '%.0f');
                    add(sprintf('GarH%s%s%s', te{1}, SN{is}, kvaw(Sk)), q.HC_harmonic_N, '%.0f');
                end
            end
        end
        q0 = HG(HG.S_kVA == Sk & abs(HG.Preload - pl) < 1e-9, :);
        rows{end+1} = sprintf('%d & %.1f & %.0f & %s \\\\', Sk, pl, q0.AgeingNoGarage_h(1), strjoin(c, ' & ')); %#ok<AGROW>
    end
end
add('GarageRows', strjoin(rows, ' '));
GS = readtable(fullfile(rd, 'garage_summary.csv'), 'TextType', 'char');
gq = @(Sk, pl, N, te, st, col) GS.(col)(GS.S_kVA == Sk & abs(GS.Preload - pl) < 1e-9 & GS.N == N ...
    & strcmp(GS.Technology, te) & strcmp(GS.Strategy, st));
add('GarAgeingBase', gq(250, 1.0, 0, 'LA', 'S1', 'AgeingHoursPerYear_harm'), '%.0f');
add('GarAgeingOneHundred', gq(250, 1.0, 100, 'LA', 'S1', 'AgeingHoursPerYear_harm'), '%.0f');
add('GarAgeingFourHundred', gq(250, 1.0, 100, 'LA', 'S4', 'AgeingHoursPerYear_harm'), '%.0f');
add('GarLifeOneHundred', gq(250, 1.0, 100, 'LA', 'S1', 'LifeYears'), '%.1f');
add('GarLifeFourHundred', gq(250, 1.0, 100, 'LA', 'S4', 'LifeYears'), '%.1f');
add('GarLifeBase', gq(250, 1.0, 0, 'LA', 'S1', 'LifeYears'), '%.0f');
add('GarUnservedFourHundred', gq(250, 1.0, 100, 'LA', 'S4', 'pctUnserved_mean'), '%.1f');
add('GarTDDOneHundred', gq(250, 1.0, 100, 'LA', 'S1', 'TDD95_mean_pct'), '%.1f');
add('GarTDDLIOneHundred', gq(250, 1.0, 100, 'LI', 'S1', 'TDD95_mean_pct'), '%.1f');
add('GarNmax', max(E.gar.N), '%d');

%% P0.5 ageing versus transformer rating ratio (reference transformer, lead-acid, 100 %)
R = load(fullfile(rd, 'mc_results.mat'), 'prof', 'E');
kr = R.E.krGrid; ip1 = find(R.E.pens == 1); ip0 = find(R.E.pens == 0);
crit = @(a) interp1(log(a(:)), kr(:), log(8760));     % rating ratio with normal ageing
a0 = 8760*squeeze(R.prof.FEQAkr(ip0, 1, 1, :));
add('KrCritBase', crit(a0), '%.2f');
for is = 1:4
    a = 8760*squeeze(R.prof.FEQAkr(ip1, 1, is, :));
    add(['KrCrit' SN{is} 'LA'], crit(a), '%.2f');
    add(['AgeingKrEight' SN{is} 'LA'], interp1(kr, a, 0.8), '%.0f');
    add(['AgeingKrSeven' SN{is} 'LA'], interp1(kr, a, 0.7), '%.0f');
end
add('KrMin', min(kr), '%.1f'); add('KrMax', max(kr), '%.1f');

%% runtime of the complete pipeline (previous full run, if available)
f = fullfile(rd, 'runtime_run_all_min.csv');
if exist(f, 'file'), add('RunAllMin', readmatrix(f), '%.0f'); else, add('RunAllMin', '--'); end
end

function w = kvaw(S)
m = containers.Map({200, 250, 400}, {'TwoHundred', 'TwoFifty', 'FourHundred'});
w = m(S);
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end

function s = fx(flag)
if iscell(flag), flag = flag{1}; end
if strcmp(flag, '>'), s = '$>$'; else, s = ''; end
end
