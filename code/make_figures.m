function make_figures(root)
%MAKE_FIGURES  Phase 7: all paper figures (300-dpi PNG + vector PDF).
%   Style: Okabe-Ito-like validated categorical palette (slots 1-4 of the
%   reference palette) + line styles/markers as secondary encoding; blue
%   single-hue ramp for ordered/sequential data; 9 pt fonts at final size
%   (single column 9 cm, double column 19 cm).
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
fd = fullfile(root, 'figures');
R = load(fullfile(root, 'results', 'mc_results.mat'));
E = R.E; prof = R.prof; names = R.names; info = R.info;
net = ieee33_data();
C = [0.165 0.471 0.839;   % #2a78d6 blue   -> S1
     0.922 0.408 0.204;   % #eb6834 orange -> S2
     0.106 0.686 0.478;   % #1baf7a aqua   -> S3
     0.929 0.631 0.000];  % #eda100 yellow -> S4
LS = {'-', '--', '-.', ':'}; MK = {'o', 's', '^', 'd'};
INK = [0.043 0.043 0.043]; INK2 = [0.32 0.32 0.31]; GRID = [0.85 0.85 0.84];
BLUE = hex2rgb({'#86b6ef','#5598e7','#2a78d6','#1c5cab','#104281','#0d366b'});
seqmap = interp1(linspace(0,1,7), hex2rgb({'#0d366b','#104281','#1c5cab','#2a78d6','#5598e7','#9ec5f4','#cde2fb'}), linspace(0,1,256));
tt = E.t0_h + (0:E.T-1)*E.dt_h;               % h from 00:00 of day d
xt = 12:4:36; xtl = arrayfun(@(h) sprintf('%02d:00', mod(h,24)), xt, 'UniformOutput', false);
ipF = numel(E.pens); itLA = 1;

%% Fig 1: feeder diagram with charging buses ----------------------------------
[f, ax] = newfig(19, 7.0);
xy = feeder_layout();
hold(ax, 'on');
for k = 1:numel(net.from)
    a = xy(net.from(k),:); b = xy(net.to(k),:);
    plot(ax, [a(1) a(1) b(1)], [a(2) b(2) b(2)], '-', 'Color', INK2, 'LineWidth', 1.0);
end
N100 = info.N100;
sz = 12 + 3.2*N100;
scatter(ax, xy(2:end,1), xy(2:end,2), sz(2:end), BLUE(3,:), 'filled', ...
    'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
plot(ax, xy(1,1), xy(1,2), 's', 'MarkerSize', 9, 'MarkerFaceColor', INK, 'MarkerEdgeColor', INK);
rb = info.refBus;
plot(ax, xy(rb,1), xy(rb,2), 'o', 'MarkerSize', sqrt(sz(rb)) + 5, 'Color', C(2,:), 'LineWidth', 1.5);
for b = 1:33
    text(ax, xy(b,1) + 0.22, xy(b,2) - 0.42, sprintf('%d', b), 'HorizontalAlignment', 'left', ...
        'FontSize', 7, 'Color', INK2);
end
text(ax, xy(1,1) - 0.4, xy(1,2) - 1.15, 'Substation (12.66 kV)', 'FontSize', 8, 'Color', INK);
plot(ax, [xy(rb,1) + 0.55, xy(rb,1) + 1.25], [xy(rb,2) + 0.25, xy(rb,2) + 0.85], '-', 'Color', C(2,:), 'LineWidth', 0.8);
text(ax, xy(rb,1) + 1.3, xy(rb,2) + 0.95, sprintf('Reference bus %d (%d E3Ws)', rb, N100(rb)), ...
    'FontSize', 8, 'Color', INK, 'VerticalAlignment', 'bottom');
% size legend
lx = 13.4; ly = 3.6;
for j = 1:3
    nn = [10 30 60]; nn = nn(j);
    scatter(ax, lx + 1.3*(j-1), ly, 12 + 3.2*nn, BLUE(3,:), 'filled', 'MarkerEdgeColor', 'w');
    text(ax, lx + 1.3*(j-1), ly - 0.75, sprintf('%d', nn), 'HorizontalAlignment', 'center', 'FontSize', 8);
end
text(ax, lx - 0.6, ly + 0.8, 'E3Ws per bus at 100 % fleet density', 'FontSize', 8);
axis(ax, 'equal'); axis(ax, 'off');
xlim(ax, [-0.8 18.5]); ylim(ax, [-3.0 5.6]);
save_fig(f, fd, 'fig01_feeder');

%% Fig 2: input data (base-load shape and ambient temperature) ------------------
B = load(fullfile(root, 'data', 'base_profiles.mat'));
dates = datetime(2023,1,1) + days(0:364); mo = month(dates);
[f, ax] = newfig(19, 6.2, 1, 2);
mlist = [1 4 7 10]; mlab = {'January','April','July','October'};
for j = 1:4
    plot(ax(1), 0:23, mean(B.Dnorm(mo == mlist(j), :), 1), LS{j}, 'Color', C(j,:), ...
        'LineWidth', 1.5, 'Marker', MK{j}, 'MarkerSize', 3.5, 'MarkerFaceColor', C(j,:), ...
        'DisplayName', mlab{j}); hold(ax(1), 'on');
    plot(ax(2), 0:23, mean(B.Tamb(mo == mlist(j), :), 1), LS{j}, 'Color', C(j,:), ...
        'LineWidth', 1.5, 'Marker', MK{j}, 'MarkerSize', 3.5, 'MarkerFaceColor', C(j,:), ...
        'DisplayName', mlab{j}); hold(ax(2), 'on');
end
xregion(ax(1), 17, 23, 'FaceColor', GRID, 'FaceAlpha', 0.5, 'HandleVisibility', 'off');
text(ax(1), 20, 0.88, 'BERC peak 17-23 h', 'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', INK2);
ylim(ax(1), [0.3 0.92]);
style(ax(1), 'Hour of day', 'Base-load multiplier m(t) (pu)', '(a) PGCB 2023 demand shape');
style(ax(2), 'Hour of day', 'Ambient temperature (\circC)', '(b) Dhaka, NASA POWER 2023');
for a = ax, xlim(a, [0 23]); xticks(a, 0:3:21); end
lg = legend(ax(1), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8); lg.Layout.Tile = 'south';
save_fig(f, fd, 'fig02_inputs');

%% Fig 3: charging and feeder-head profiles per strategy (100 %, lead-acid) ----
[f, ax] = newfig(19, 6.4, 1, 2);
for is = 1:4
    plot(ax(1), tt, squeeze(prof.Pev(ipF, itLA, is, :)), LS{is}, 'Color', C(is,:), 'LineWidth', 1.5, ...
        'DisplayName', E.stratNames{is}); hold(ax(1), 'on');
    plot(ax(2), tt, squeeze(prof.Phead(ipF, itLA, is, :))/1e3, LS{is}, 'Color', C(is,:), 'LineWidth', 1.5, ...
        'DisplayName', E.stratNames{is}); hold(ax(2), 'on');
end
plot(ax(2), tt, squeeze(prof.Phead(1, itLA, 1, :))/1e3, '-', 'Color', INK2, 'LineWidth', 1.0, ...
    'DisplayName', 'No E3W charging');
for a = ax
    xregion(a, 17, 23, 'FaceColor', GRID, 'FaceAlpha', 0.5, 'HandleVisibility', 'off');
    xlim(a, [12 36]); xticks(a, xt); xticklabels(a, xtl);
end
style(ax(1), 'Time', 'E3W charging load (kW)', '(a) E3W charging demand');
style(ax(2), 'Time', 'Feeder-head active power (MW)', '(b) Feeder demand incl. losses');
lg = legend(ax(2), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8, 'NumColumns', 5);
lg.Layout.Tile = 'south';
save_fig(f, fd, 'fig03_profiles');

%% Fig 4: voltage profile along the feeder at the daily minimum ----------------
[f, ax] = newfig(9, 6.4);
main = [1:18]; lat3 = [3 23 24 25]; lat6 = [6 26:33];
plot(ax, main, squeeze(prof.Vprof(1, itLA, 1, main)), '-', 'Color', INK2, 'LineWidth', 1.0, ...
    'DisplayName', 'No E3W charging'); hold(ax, 'on');
for is = 1:4
    plot(ax, main, squeeze(prof.Vprof(ipF, itLA, is, main)), LS{is}, 'Color', C(is,:), 'LineWidth', 1.5, ...
        'Marker', MK{is}, 'MarkerSize', 3, 'MarkerFaceColor', C(is,:), 'DisplayName', E.stratNames{is});
end
yline(ax, E.Vlimit, ':', 'Color', INK, 'HandleVisibility', 'off');
text(ax, 2, E.Vlimit + 0.002, '0.95 pu', 'FontSize', 8, 'Color', INK, 'VerticalAlignment', 'bottom');
style(ax, 'Bus (main feeder 1-18)', 'Voltage (pu)', '');
xlim(ax, [1 18]); xticks(ax, 1:2:18);
legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 7.5);
save_fig(f, fd, 'fig04_voltage_profile');

%% Fig 5: voltage heatmap bus x time (100 %, lead-acid), S1 and S4 -------------
[f, ax] = newfig(19, 6.8, 1, 2);
v0 = prof.Vheat0;
dv1 = 1e3*(squeeze(prof.Vheat(itLA, 1, :, :)) - v0); dv4 = 1e3*(squeeze(prof.Vheat(itLA, 4, :, :)) - v0);
cl = [min([dv1(:); dv4(:)]) 0];
imagesc(ax(1), tt, 1:33, dv1, cl); imagesc(ax(2), tt, 1:33, dv4, cl);
for a = ax
    set(a, 'YDir', 'normal'); colormap(a, seqmap); xticks(a, xt); xticklabels(a, xtl);
end
style(ax(1), 'Time', 'Bus', '(a) S1 uncontrolled'); style(ax(2), 'Time', 'Bus', '(b) S4 valley-filling (LP)');
for a = ax, grid(a, 'off'); end
cb = colorbar(ax(2)); cb.Label.String = 'Mean voltage change (10^{-3} pu)'; cb.FontSize = 8;
save_fig(f, fd, 'fig05_voltage_heatmap');

%% Fig 6: losses and peak vs penetration --------------------------------------
[f, ax] = newfig(19, 6.4, 1, 2);
iL = strcmp(names, 'Eloss_kWh'); iP = strcmp(names, 'Ppeak_kW');
pp = 100*E.pens; off = [-1.2 -0.4 0.4 1.2];
for is = 1:4
    for jj = 1:2
        idx = iL; if jj == 2, idx = iP; end
        X = squeeze(R.Mall(:, itLA, is, idx, :)) - squeeze(R.Mall(1, itLA, 1, idx, :))';
        mu = mean(X, 2); lo = prctile(X, 5, 2); hi = prctile(X, 95, 2);
        errorbar(ax(jj), pp + off(is), mu, mu - lo, hi - mu, LS{is}, 'Color', C(is,:), 'LineWidth', 1.3, ...
            'Marker', MK{is}, 'MarkerSize', 4, 'MarkerFaceColor', C(is,:), 'CapSize', 3, ...
            'DisplayName', E.stratNames{is}); hold(ax(jj), 'on');
    end
end
style(ax(1), 'Additional E3W fleet density (% of national average)', 'Increase in daily energy loss (kWh)', '(a) Feeder energy losses');
style(ax(2), 'Additional E3W fleet density (% of national average)', 'Increase in daily peak demand (kW)', '(b) Feeder peak demand');
for a = ax, xlim(a, [-4 104]); xticks(a, pp); end
legend(ax(1), 'Location', 'northwest', 'Box', 'off', 'FontSize', 7.5);
save_fig(f, fd, 'fig06_losses_peak');

%% Fig 7: transformer hot spot and ageing ---------------------------------------
[f, ax] = newfig(19, 6.6, 1, 2);
plot(ax(1), tt, squeeze(prof.thHref(1, itLA, 1, :)), '-', 'Color', INK2, 'LineWidth', 1.0, ...
    'DisplayName', 'No E3W charging'); hold(ax(1), 'on');
for is = 1:4
    plot(ax(1), tt, squeeze(prof.thHref(ipF, itLA, is, :)), LS{is}, 'Color', C(is,:), 'LineWidth', 1.5, ...
        'DisplayName', E.stratNames{is});
end
xlim(ax(1), [12 36]); xticks(ax(1), xt); xticklabels(ax(1), xtl);
style(ax(1), 'Time', 'Hot-spot temperature (\circC)', sprintf('(a) Bus %d transformer, mean day', info.refBus));
legend(ax(1), 'Location', 'southwest', 'Box', 'off', 'FontSize', 7.5);
iF = strcmp(names, 'FEQA_ref'); iFh = strcmp(names, 'FEQA_ref_harm');
Y = zeros(4, 3); Yh = Y;
for is = 1:4
    for it = 1:3
        Y(is, it) = 8760*mean(R.Mall(ipF, it, is, iF, :), 'omitnan');
        Yh(is, it) = 8760*mean(R.Mall(ipF, it, is, iFh, :), 'omitnan');
    end
end
base0 = 8760*mean(R.Mall(1, 1, 1, iF, :), 'omitnan');
TC = BLUE([2 4 6], :);
bh = bar(ax(2), 1:4, Yh, 'grouped', 'BarWidth', 0.85, 'EdgeColor', 'w', 'LineWidth', 0.8);
for it = 1:3, bh(it).FaceColor = TC(it,:); bh(it).DisplayName = E.techNames{it}; end
hold(ax(2), 'on');
yline(ax(2), base0, '--', 'Color', INK2, 'LineWidth', 1.0, 'DisplayName', 'No E3W charging');
xticks(ax(2), 1:4); xticklabels(ax(2), {'S1','S2','S3','S4'});
style(ax(2), 'Charging strategy (100 % fleet density)', 'Equivalent ageing (h per year)', ...
    '(b) Ageing incl. harmonic losses');
ylim(ax(2), [0 1.45*max(Yh(:))]);
legend(ax(2), 'Location', 'north', 'Box', 'off', 'FontSize', 7.5, 'NumColumns', 2);
save_fig(f, fd, 'fig07_transformer');

%% Fig 8: Simulink waveforms (charger A vs B, N = 40) ---------------------------
P = load(fullfile(root, 'results', 'pq_results.mat'));
Nw = max(P.cfg.Nlist);
A = P.S.(sprintf('A_N%d', Nw)); Bq = P.S.(sprintf('B_N%d', Nw));
[f, ax] = newfig(19, 6.6, 1, 2);
phc = C(1:3, :);
for jj = 1:2
    if jj == 1, W = A.wave; else, W = Bq.wave; end
    for k = 1:3
        plot(ax(jj), 1e3*W.t, W.ig(:,k), LS{k}, 'Color', phc(k,:), 'LineWidth', 1.3, ...
            'DisplayName', sprintf('Phase %s', char('a' + k - 1))); hold(ax(jj), 'on');
    end
    plot(ax(jj), 1e3*W.t, W.in, '-', 'Color', INK, 'LineWidth', 1.1, 'DisplayName', 'Neutral');
    xlim(ax(jj), [0 40]);
end
style(ax(1), 'Time (ms)', 'Current (A)', sprintf('(a) Charger A cluster, N = %d', Nw));
style(ax(2), 'Time (ms)', 'Current (A)', sprintf('(b) Charger B (PFC) cluster, N = %d', Nw));
yl = [min([A.wave.ig(:); A.wave.in(:); Bq.wave.ig(:)]) max([A.wave.ig(:); A.wave.in(:); Bq.wave.ig(:)])]*1.1;
ylim(ax(1), yl); ylim(ax(2), yl);
legend(ax(1), 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7.5, 'NumColumns', 4);
save_fig(f, fd, 'fig08_waveforms');

%% Fig 9: harmonic spectrum vs IEEE 519 ------------------------------------------
[f, ax] = newfig(19, 6.4);
h = (2:25)';
bb = bar(ax, h, [A.Ih_pct_of_IL(h) Bq.Ih_pct_of_IL(h)], 'grouped', 'BarWidth', 0.9, ...
    'EdgeColor', 'w', 'LineWidth', 0.6);
bb(1).FaceColor = C(1,:); bb(1).DisplayName = sprintf('Charger A, N = %d', Nw);
bb(2).FaceColor = C(2,:); bb(2).DisplayName = sprintf('Charger B (PFC), N = %d', Nw);
hold(ax, 'on');
stairs(ax, [h - 0.5; h(end) + 0.5], [A.lim_individual(h); A.lim_individual(h(end))], '-', ...
    'Color', INK, 'LineWidth', 1.3, 'DisplayName', sprintf('IEEE 519-2022 limit (I_{SC}/I_L = %.0f)', A.IscIL));
style(ax, 'Harmonic order h', 'Harmonic current (% of I_L)', '');
xlim(ax, [1.4 25.6]); xticks(ax, 2:25); ax.XGrid = 'off';
legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8);
save_fig(f, fd, 'fig09_spectrum');

%% Fig 10: tornado ---------------------------------------------------------------
SA = readtable(fullfile(root, 'results', 'sensitivity.csv'));
[f, ax] = newfig(19, 7.2, 1, 2);
tornado(ax(1), SA, 'AgeingHoursPerYear_ref_harm', 'S1', 'Transformer ageing incl. harmonics (h/yr, log scale)', '(a) Ageing, S1', C, INK2, true);
tornado(ax(2), SA, 'Vmin_mean_pu', 'S1', 'Mean daily minimum voltage (pu)', '(b) Min. voltage, S1', C, INK2, false);
hL = patch(ax(2), nan, nan, C(1,:), 'EdgeColor', 'w', 'DisplayName', 'Parameter low');
hH = patch(ax(2), nan, nan, C(2,:), 'EdgeColor', 'w', 'DisplayName', 'Parameter high');
lg = legend(ax(2), [hL hH], 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8); lg.Layout.Tile = 'south';
save_fig(f, fd, 'fig10_tornado');
revision_figures(root, fd, C, LS, MK, INK, INK2, GRID, BLUE, @newfig, @style, @save_fig);
revision_figures_p1(root, fd, C, LS, MK, INK, INK2, GRID, BLUE, @newfig, @style, @save_fig);
fprintf('make_figures: figures written to %s\n', fd);
end

% ======================================================================
function tornado(ax, SA, col, strat, xl, ttl, C, INK2, uselog)
S = SA(strcmp(SA.Strategy, strat), :);
base = S.(col)(strcmp(S.Parameter, 'Base'));
pars = unique(S.Parameter(~strcmp(S.Parameter, 'Base')), 'stable');
lo = zeros(numel(pars),1); hi = lo;
for k = 1:numel(pars)
    v = S.(col)(strcmp(S.Parameter, pars{k}));
    lo(k) = min([v; base]); hi(k) = max([v; base]);
end
if uselog, w = log(hi) - log(lo); else, w = hi - lo; end
[~, ord] = sort(w, 'ascend');
% bars coloured by the PARAMETER level (low / high), drawn as two half-height
% bars from the base value, so that both levels stay visible when they move
% the metric in the same direction
for j = 1:numel(ord)
    k = ord(j);
    lv = S(strcmp(S.Parameter, pars{k}), :);
    vLow = lv.(col)(1); vHigh = lv.(col)(2);
    if strcmp(pars{k}, 'Fleet density (household demand)'), [vLow, vHigh] = deal(vHigh, vLow); end
    patch(ax, [min(base, vLow) max(base, vLow) max(base, vLow) min(base, vLow)], j + [0.02 0.02 0.34 0.34], ...
        C(1,:), 'EdgeColor', 'w'); hold(ax, 'on');
    patch(ax, [min(base, vHigh) max(base, vHigh) max(base, vHigh) min(base, vHigh)], j + [-0.34 -0.34 -0.02 -0.02], ...
        C(2,:), 'EdgeColor', 'w');
end
xline(ax, base, '-', 'Color', INK2, 'LineWidth', 1.0);
yticks(ax, 1:numel(ord)); yticklabels(ax, pars(ord)); ylim(ax, [0.4 numel(ord) + 0.6]);
if uselog
    set(ax, 'XScale', 'log');
    xlim(ax, [0.7*min(lo) 1.5*max(hi)]);
else
    r = max(hi - lo); xlim(ax, [min(lo) - 0.1*r, max(hi) + 0.1*r]);
end
style(ax, xl, '', sprintf('%s (base %.4g)', ttl, base));
ax.YAxis.FontSize = 8; ax.YGrid = 'off';
end

function [f, ax] = newfig(wcm, hcm, nr, nc)
if nargin < 3, nr = 1; nc = 1; end
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 wcm hcm], 'Color', 'w');
tl = tiledlayout(f, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(1, nr*nc);
for k = 1:nr*nc, ax(k) = nexttile(tl); end
end

function style(ax, xl, yl, ttl)
set(ax, 'FontSize', 9, 'FontName', 'Helvetica', 'LineWidth', 0.6, 'TickDir', 'out', ...
    'Box', 'off', 'XColor', [0.32 0.32 0.31], 'YColor', [0.32 0.32 0.31], ...
    'GridColor', [0.85 0.85 0.84], 'GridAlpha', 1, 'Layer', 'top');
grid(ax, 'on');
if ~isempty(xl), xlabel(ax, xl, 'Color', [0.043 0.043 0.043]); end
if ~isempty(yl), ylabel(ax, yl, 'Color', [0.043 0.043 0.043]); end
if ~isempty(ttl), title(ax, ttl, 'FontWeight', 'normal', 'FontSize', 9, 'Color', [0.043 0.043 0.043]); end
end

function save_fig(f, fd, name)
exportgraphics(f, fullfile(fd, [name '.png']), 'Resolution', 300);
exportgraphics(f, fullfile(fd, [name '.pdf']), 'ContentType', 'vector');
close(f);
end

function rgb = hex2rgb(c)
rgb = zeros(numel(c), 3);
for k = 1:numel(c)
    h = c{k}(2:end);
    rgb(k,:) = [hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))]/255;
end
end

function xy = feeder_layout()
xy = zeros(33, 2);
for b = 1:18, xy(b,:) = [b - 1, 0]; end
for j = 1:4, xy(18 + j, :) = [1 + j, 2.0]; end          % 19-22 from bus 2
for j = 1:3, xy(22 + j, :) = [2 + j, 3.6]; end          % 23-25 from bus 3
for j = 1:8, xy(25 + j, :) = [5 + j, -2.0]; end         % 26-33 from bus 6
end
