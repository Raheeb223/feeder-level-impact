function revision_macros_p3(root, add)
%REVISION_MACROS_P3  Macros of the E3W road test (analyse_field_test.m ->
%   results/field_test.mat). Called by make_macros.
L = load(fullfile(root, 'results', 'field_test.mat')); F = L.F;
add('FTdur', F.durMin, '%.0f'); add('FTlastDrive', F.lastDriveMin, '%.1f');
add('FTAh', F.Ah, '%.1f'); add('FTAhRaw', F.AhRaw, '%.1f'); add('FToffset', F.offsetPct, '%.1f');
add('FTkWh', F.kWh, '%.2f'); add('FTrate', F.rate, '%.2f');
add('FTImean', F.Imean, '%.1f'); add('FTIpeak', F.Ipeak, '%.1f'); add('FTIdrive', F.Idrive, '%.1f');
add('FTdrive', 100*F.driveShare, '%.0f'); add('FTthr', F.thrA, '%.2f');
add('FTV', F.Vpack, '%.0f'); add('FTAhAcc', F.AhAcc, '%.1f'); add('FTmeterAcc', 100*F.meterAcc, '%.1f'); add('FTmeterDig', F.meterDigitsA, '%.2f'); add('FTmeterRes', F.meterRes, '%.2f');
add('FTEbattModel', F.EbattModel, '%.1f'); add('FThModel', F.hModel, '%.1f');
add('FTEbattFieldLo', F.EbattFieldLo, '%.1f'); add('FTEbattFieldHi', F.EbattFieldHi, '%.1f');
add('FThFieldLo', F.hFieldLo, '%.1f'); add('FThFieldHi', F.hFieldHi, '%.1f');
add('FTEgrid', F.EgridPack, '%.2f'); add('FTcycles', F.cyclesModel, '%.1f');
end
