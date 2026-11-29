function revision_figures(root, fd, C, LS, MK, INK, INK2, GRID, BLUE, newfig, style, save_fig)
%REVISION_FIGURES  Figures added in revision R1 (called by make_figures).
%   fig12_deembedded : base shape with and without today's E3W charging
%   fig13_hosting    : hosting capacity (feeder) and garage hotspot results
%   fig14_rating     : reference-transformer ageing versus rating ratio
E = ev_parameters();

%% Fig 12: de-embedded base-load shape ------------------------------------------
D = load(fullfile(root, 'data', 'base_profiles_deembedded.mat')); DE = D.DE;
B = load(fullfile(root, 'data', 'base_profiles.mat'));
dates = datetime(2023,1,1) + days(0:364); su = ismember(month(dates), 4:9);
[f, ax] = newfig(19, 6.4, 1, 2);
xregion(ax(1), 17, 23, 'FaceColor', GRID, 'FaceAlpha', 0.5, 'HandleVisibility', 'off'); hold(ax(1), 'on');
plot(ax(1), 0:23, mean(B.Dnorm(su, :), 1), LS{1}, 'Color', C(1,:), 'LineWidth', 1.5, 'Marker', MK{1}, ...
    'MarkerSize', 3.5, 'MarkerFaceColor', C(1,:), 'DisplayName', 'PGCB 2023 (original)');
for j = 1:numel(DE.frac)
    plot(ax(1), 0:23, mean(DE.Dnorm{j}(su, :), 1), LS{j+1}, 'Color', C(j+1,:), 'LineWidth', 1.5, ...
        'Marker', MK{j+1}, 'MarkerSize', 3.5, 'MarkerFaceColor', C(j+1,:), ...
        'DisplayName', sprintf('De-embedded, f = %.0f %%', 100*DE.frac(j)));
end
style(ax(1), 'Hour of day', 'Base-load multiplier m(t) (pu)', '(a) Mean summer (Apr-Sep) shape');
xlim(ax(1), [0 23]); xticks(ax(1), 0:3:21);
xregion(ax(2), 17, 23, 'FaceColor', GRID, 'FaceAlpha', 0.5, 'HandleVisibility', 'off'); hold(ax(2), 'on');
bar(ax(2), 0:23, E.nE3W_BD * DE.pVeh24 / 1000, 0.8, 'FaceColor', BLUE(3,:), 'EdgeColor', 'w', ...
    'DisplayName', 'Estimated national E3W charging, f = 100 %');
style(ax(2), 'Hour of day', 'Power (MW)', '(b) Uncontrolled charging of today''s fleet');
xlim(ax(2), [-0.6 23.6]); xticks(ax(2), 0:3:21);
lg = legend(ax(1), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8); lg.Layout.Tile = 'south';
save_fig(f, fd, 'fig12_deembedded');

%% Fig 13: hosting capacity -----------------------------------------------------
HF = readtable(fullfile(root, 'results', 'hosting_feeder.csv'), 'TextType', 'char');
GS = readtable(fullfile(root, 'results', 'garage_summary.csv'), 'TextType', 'char');
[f, ax] = newfig(19, 6.8, 1, 3);
TC = BLUE([3 6], :); tl = {'All lead-acid (charger A)', 'All Li-ion (charger B)'};
Y = zeros(4, 2); lab = cell(4, 2);
code = containers.Map({'voltage', 'thermal', 'harmonics', 'none'}, {'V', 'T', 'H', '>'});
te = {'LA', 'LI'};
for j = 1:2
    for is = 1:4
        q = HF(strcmp(HF.Technology, te{j}) & strcmp(HF.Strategy, sprintf('S%d', is)), :);
        Y(is, j) = q.HC_pct; lab{is, j} = code(q.BindingLimit{1});
    end
end
bh = bar(ax(1), 1:4, Y, 'grouped', 'BarWidth', 0.85, 'EdgeColor', 'w');
for j = 1:2, bh(j).FaceColor = TC(j, :); bh(j).DisplayName = tl{j}; end
hold(ax(1), 'on');
for j = 1:2
    xe = bh(j).XEndPoints;
    for is = 1:4
        text(ax(1), xe(is), Y(is, j) + 8, lab{is, j}, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', 8, 'Color', INK);
    end
end
xticks(ax(1), 1:4); xticklabels(ax(1), {'S1', 'S2', 'S3', 'S4'});
ylim(ax(1), [0 100*max(E.host.pens)*1.15]);
style(ax(1), 'Strategy', 'Hosting capacity (% of national density)', '(a) Feeder (V/T/H = binding limit)');
lg = legend(ax(1), 'Location', 'northwest', 'Box', 'off', 'FontSize', 7.5);
% garage: annual ageing vs vehicles, 250 kVA, preload 1.0, lead-acid
for is = 1:4
    q = GS(GS.S_kVA == 250 & abs(GS.Preload - 1.0) < 1e-9 & strcmp(GS.Technology, 'LA') & ...
        strcmp(GS.Strategy, sprintf('S%d', is)), :);
    q = sortrows(q, 'N');
    semilogy(ax(2), q.N, q.AgeingHoursPerYear_harm, LS{is}, 'Color', C(is,:), 'LineWidth', 1.5, ...
        'Marker', MK{is}, 'MarkerSize', 3.5, 'MarkerFaceColor', C(is,:), 'DisplayName', sprintf('S%d', is));
    hold(ax(2), 'on');
end
yline(ax(2), 8760, ':', 'Color', INK, 'LineWidth', 1.0, 'HandleVisibility', 'off');
text(ax(2), 5, 8760*1.8, '8760 h/yr', 'FontSize', 8, 'Color', INK, 'HorizontalAlignment', 'left');
set(ax(2), 'YScale', 'log');
style(ax(2), 'Vehicles in the garage', 'Ageing incl. harmonics (h/yr)', '(b) Garage, 250 kVA, preload 1.0');
legend(ax(2), 'Location', 'northwest', 'Box', 'off', 'FontSize', 7.5);
% garage: IEEE 519 limit utilisation vs vehicles (S1), lead-acid vs Li-ion
for j = 1:2
    q = GS(GS.S_kVA == 250 & abs(GS.Preload - 1.0) < 1e-9 & strcmp(GS.Technology, te{j}) & ...
        strcmp(GS.Strategy, 'S1'), :);
    q = sortrows(q, 'N');
    plot(ax(3), q.N, q.HarmUtil95_mean, LS{j}, 'Color', TC(j,:), 'LineWidth', 1.5, 'Marker', MK{j}, ...
        'MarkerSize', 3.5, 'MarkerFaceColor', TC(j,:), 'DisplayName', tl{j}); hold(ax(3), 'on');
end
yline(ax(3), 1, ':', 'Color', INK, 'LineWidth', 1.0, 'HandleVisibility', 'off');
text(ax(3), 295, 1.25, 'IEEE 519 limit', 'FontSize', 8, 'Color', INK, 'HorizontalAlignment', 'right');
style(ax(3), 'Vehicles in the garage', 'Harmonic limit utilisation (-)', '(c) Garage, 250 kVA, S1');
legend(ax(3), 'Location', 'northwest', 'Box', 'off', 'FontSize', 7.5);
ylim(ax(3), [0 1.35*max(ylim(ax(3)))]);
save_fig(f, fd, 'fig13_hosting');

%% Fig 14: ageing versus transformer rating ratio --------------------------------
R = load(fullfile(root, 'results', 'mc_results.mat'), 'prof', 'E');
kr = R.E.krGrid; ip1 = find(R.E.pens == 1); ip0 = find(R.E.pens == 0);
[f, ax] = newfig(9, 7.0);
semilogy(ax, kr, 8760*squeeze(R.prof.FEQAkr(ip0, 1, 1, :)), '-', 'Color', INK2, 'LineWidth', 1.2, ...
    'DisplayName', 'No E3W charging'); hold(ax, 'on');
for is = 1:4
    semilogy(ax, kr, 8760*squeeze(R.prof.FEQAkr(ip1, 1, is, :)), LS{is}, 'Color', C(is,:), 'LineWidth', 1.5, ...
        'Marker', MK{is}, 'MarkerSize', 3, 'MarkerFaceColor', C(is,:), 'MarkerIndices', 1:4:numel(kr), ...
        'DisplayName', sprintf('S%d, 100 %%', is));
end
yline(ax, 8760, ':', 'Color', INK, 'LineWidth', 1.0, 'HandleVisibility', 'off');
text(ax, max(kr) - 0.01, 8760/1.7, sprintf('8760 h/yr (%.1f-year life)', E.tr.life_h/8760), 'FontSize', 8, 'Color', INK, 'HorizontalAlignment', 'right');
set(ax, 'YScale', 'log');
style(ax, 'Rating / pre-E3W peak kVA (-)', 'Ageing incl. harmonics (h/yr)', '');
xlim(ax, [min(kr) max(kr)]);
legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 7.5);
save_fig(f, fd, 'fig14_rating');
end
