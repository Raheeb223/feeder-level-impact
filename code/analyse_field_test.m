function F = analyse_field_test(root)
%ANALYSE_FIELD_TEST  Road test of one E3W: battery current from full charge to cut-off.
%   Input  : data/field_test_normal.csv (time_s, current_A, corrected_A, state), the
%            author's road test of one E3W.
%   Method : DC clamp meter (UNI-T UT203+), display video-recorded and transcribed at
%            1 s intervals by the author; readings <= F.thrA (meter offset, the meter was
%            not zeroed, and standstill) were set to zero by the author ("corrected").
%            Pack: four 12 V lead-acid batteries in series; the pack voltage is taken as
%            a constant 48 V (ASSUMPTION; voltage was not recorded).
%   Output : results/field_test.mat (struct F), results/field_test.csv,
%            figures/figS6_fieldtest.(pdf|png).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
csvF = fullfile(root, 'data', 'field_test_normal.csv');
assert(isfile(csvF), 'analyse_field_test: %s not found', csvF);
T = readtable(csvF, 'TextType', 'string');
t = T.time_s; I = T.current_A; Ic = T.corrected_A;
assert(all(diff(t) == 1), 'field test: time steps are not 1 s');
dt = 1;                                            % s
F.thrA = 0.85;                                     % A, author's motor-off threshold
assert(all((I <= F.thrA & Ic == 0) | (I > F.thrA & Ic == I)), 'corrected current does not follow the threshold rule');
F.Vpack = 48;                                      % V, ASSUMPTION (4 x 12 V lead-acid, nominal)
F.meterAcc = 0.025;                                % DC accuracy, relative part: +-(2.5 % + 5 digits), UNIT2026
F.meterRes = 0.01;                                 % A, resolution of the 40 A range (4000 counts)
F.meterDigitsA = 5 * F.meterRes;                   % A, digit part of the accuracy
assert(max(I) < 40, 'field test: readings outside the 40 A range');
assert(all(abs(I/F.meterRes - round(I/F.meterRes)) < 1e-6), 'field test: readings finer than 0.01 A');
F.n = numel(t); F.durMin = (t(end) - t(1) + dt) / 60;
F.Ah = sum(Ic) * dt / 3600; F.AhRaw = sum(I) * dt / 3600;
F.offsetPct = 100 * (F.AhRaw - F.Ah) / F.Ah;
F.AhAcc = F.meterAcc * F.Ah + F.meterDigitsA * sum(Ic > 0) * dt / 3600;  % Ah, worst case (systematic) effect of the meter accuracy
%          (the digit part applies only to the non-zero readings; zeros were set by the threshold rule)
F.kWh = F.Ah * F.Vpack / 1000;
F.Imean = mean(Ic); F.Ipeak = max(I); F.Idrive = mean(Ic(Ic > 0));
F.driveShare = mean(Ic > 0);
F.lastDriveMin = t(find(Ic > 0, 1, 'last')) / 60;
F.rate = F.kWh / (F.durMin / 60);                  % kWh per hour of operation (battery side)
F.Pmean = F.Imean * F.Vpack;                       % W
% comparison with the model and the field value (grid -> battery side)
E = apply_pq_to_params(root, ev_parameters());
VS = readtable(fullfile(root, 'results', 'mc_vehicle_stats.csv'));
eta = E.etaCh_LA * E.etaBat_LA;                    % grid -> stored energy, lead-acid
F.EbattModel = mean(VS.EreqLA_kWh) * eta;          % kWh/day drawn from the pack in the model
F.hModel = F.EbattModel / F.rate;                  % h of operation that this energy represents
F.EbattFieldLo = min(E.Efield_kWh) * eta; F.EbattFieldHi = max(E.Efield_kWh) * eta;
F.hFieldLo = F.EbattFieldLo / F.rate; F.hFieldHi = F.EbattFieldHi / F.rate;
F.EgridPack = F.kWh / eta;                         % grid energy to recharge the tested pack
F.cyclesModel = F.EbattModel / F.kWh;              % full discharges of the tested pack per model day
save(fullfile(root, 'results', 'field_test.mat'), 'F');
fn = fieldnames(F); v = struct2cell(F);
writetable(table(fn, cell2mat(v), 'VariableNames', {'Quantity', 'Value'}), fullfile(root, 'results', 'field_test.csv'));
fprintf('Field test: %.1f min, %.2f Ah (raw %.2f), %.3f kWh at %d V, %.3f kWh/h, mean %.2f A, peak %.2f A, driving %.0f %%\n', ...
    F.durMin, F.Ah, F.AhRaw, F.kWh, F.Vpack, F.rate, F.Imean, F.Ipeak, 100*F.driveShare);
fprintf('  model %.2f kWh/day -> %.1f h; field %.1f-%.1f kWh -> %.1f-%.1f h; recharge %.2f kWh from grid\n', ...
    F.EbattModel, F.hModel, F.EbattFieldLo, F.EbattFieldHi, F.hFieldLo, F.hFieldHi, F.EgridPack);

%% Supplementary figure: current and cumulative charge ----------------------------------
INK = [0.043 0.043 0.043]; INK2 = [0.32 0.32 0.31]; BLUE = [0.165 0.471 0.839]; LBLUE = [0.62 0.77 0.95];
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 19 6.5], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
tm = t / 60;
ax = nexttile(tl); hold(ax, 'on');
plot(ax, tm, I, '-', 'Color', LBLUE, 'LineWidth', 0.4, 'DisplayName', 'Reading (1 s)');
k = 60; Im = movmean(Ic, k);
plot(ax, tm, Im, '-', 'Color', BLUE, 'LineWidth', 1.6, 'DisplayName', '60 s moving mean');
xlim(ax, [0 ceil(F.durMin / 10) * 10]);
legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8);
sty(ax, 'Time from full charge (min)', 'Battery current (A)', '(a) Battery current');
ax = nexttile(tl); hold(ax, 'on');
plot(ax, tm, cumsum(Ic) * dt / 3600, '-', 'Color', INK, 'LineWidth', 1.6);
xlim(ax, [0 ceil(F.durMin / 10) * 10]);
text(ax, tm(end), F.Ah, sprintf('  %.1f Ah', F.Ah), 'FontSize', 8, 'Color', INK, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
sty(ax, 'Time from full charge (min)', 'Cumulative charge (Ah)', '(b) Charge delivered by the pack');
fd = fullfile(root, 'figures');
exportgraphics(f, fullfile(fd, 'figS6_fieldtest.png'), 'Resolution', 300);
exportgraphics(f, fullfile(fd, 'figS6_fieldtest.pdf'), 'ContentType', 'vector');
close(f);
    function sty(a, xl, yl, ttl)
        set(a, 'FontSize', 9, 'FontName', 'Helvetica', 'LineWidth', 0.6, 'TickDir', 'out', 'Box', 'off', ...
            'XColor', INK2, 'YColor', INK2, 'GridColor', [0.85 0.85 0.84], 'GridAlpha', 1, 'Layer', 'top');
        grid(a, 'on');
        xlabel(a, xl, 'Color', INK); ylabel(a, yl, 'Color', INK);
        title(a, ttl, 'FontWeight', 'normal', 'FontSize', 9, 'Color', INK);
    end
end
