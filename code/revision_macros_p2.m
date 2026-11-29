function revision_macros_p2(root, add)
%REVISION_MACROS_P2  Macros of the plausibility checks of assumed parameters
%   (validate_assumptions.m -> results/assumption_checks.mat). Called by make_macros.
L = load(fullfile(root, 'results', 'assumption_checks.mat')); V = L.V;
add('VPgridLA', V.PgridLA, '%.2f');
add('VPfieldLo', V.PfieldLo, '%.2f'); add('VPfieldHi', V.PfieldHi, '%.2f');
add('VShareAfter', 100*V.shareAfter21, '%.0f');
add('VPeakPerHH', V.peakPerHH, '%.2f');
add('VVehPerKWnat', V.vehPerKWnat, '%.2f'); add('VVehPerKWmodel', V.vehPerKWmodel, '%.2f');
add('VAlphaPerKW', V.alphaPerKW, '%.0f');
add('VMinResidual', 100*V.minResidual, '%.0f');
add('VMinResidualHalf', 100*V.minResidualHalf, '%.0f');
add('VMinResidualHour', sprintf('%02d:00', V.minResidualHour));
add('VShareHoursBelowHalf', 100*V.shareHoursBelowHalf, '%.0f');
add('VKnight', V.Knight, '%.2f'); add('VKnightMax', V.KnightMax, '%.2f');
add('VPQbase', 100*V.PQbaseFrac, '%.0f');
add('VRtwenty', V.R20, '%.2f'); add('VRseventy', V.R70, '%.2f');
add('VXabc', V.Xabc, '%.2f'); add('VXopen', V.Xopen, '%.2f');
add('VRlv', V.Rlv, '%.2f'); add('VXlv', V.Xlv, '%.2f');
add('VTinsMM', 1e3*V.tIns, '%.1f'); add('VDopen', V.Dopen, '%.1f');
add('VSTmaxAgePeak', V.STmaxAgePeak, '%.2f'); add('VSTmaxUns', V.STmaxUns, '%.2f');
% inputs of the checks quoted in the text (night window, conductor temperatures, thermal data)
add('VWinStart', sprintf('%02d:00', V.winStart)); add('VWinEnd', sprintf('%02d:00', mod(V.winEnd, 24)));
add('VTlo', V.Tlo, '%.0f'); add('VThi', V.Thi, '%.0f');
E = ev_parameters();
add('TrTOR', E.tr.dTO_R, '%.0f'); add('TrHR', E.tr.dH_R, '%.0f');
end
