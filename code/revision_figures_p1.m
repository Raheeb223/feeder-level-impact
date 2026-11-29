function revision_figures_p1(root, fd, C, LS, MK, INK, INK2, GRID, BLUE, newfig, style, save_fig)
%REVISION_FIGURES_P1  Figures added in revision R1, step P1 (called by make_figures).
%   fig15_convergence : Monte Carlo running mean and bootstrap 95 % interval
%   fig16_sobol       : Sobol first-order and total indices
%   fig17_harmonics   : IEC 61000-3-2 single-charger test, charger diversity,
%                       background distortion
%   fig18_strategies  : realisable strategies S2b, S4-FE, S5 and the charging taper
rd = fullfile(root, 'results');
E = ev_parameters();
TC = BLUE([3 6], :);                     % lead-acid, Li-ion (as Fig. 13)

%% Fig 15: convergence ------------------------------------------------------------
L = load(fullfile(rd, 'statistics.mat')); ST = L.ST;
CV = readtable(fullfile(rd, 'convergence.csv'), 'TextType', 'char');
[f, ax] = newfig(19, 6.4, 1, 2);
mets = {'Ppeak_kW', 1e-3, 'Feeder peak (MW)', '(a) Daily feeder peak'; ...
        'FEQA_ref_harm', 1, 'Ageing (h/yr)', '(b) Ageing of the reference transformer'};
sc = [1 4];
for m = 1:2
    hold(ax(m), 'on');
    for j = 1:2
        is = sc(j);
        q = CV(strcmp(CV.Strategy, sprintf('S%d', is)) & strcmp(CV.Metric, mets{m, 1}), :);
        fill(ax(m), [q.nDays; flipud(q.nDays)], mets{m, 2}*[q.CI_low; flipud(q.CI_high)], C(is, :), ...
            'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        y = ST.run.(sprintf('S%d_%s', is, mets{m, 1})) * mets{m, 2};
        plot(ax(m), 1:numel(y), y, LS{j}, 'Color', C(is, :), 'LineWidth', 1.4, ...
            'DisplayName', sprintf('%s: running mean, 95 %% bootstrap interval', E.stratNames{is}));
    end
    set(ax(m), 'XScale', 'log'); xlim(ax(m), [10 numel(y)]);
    style(ax(m), 'Number of Monte Carlo days', mets{m, 3}, mets{m, 4});
end
lg = legend(ax(1), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8); lg.Layout.Tile = 'south';
save_fig(f, fd, 'fig15_convergence');

%% Fig 16: Sobol indices -----------------------------------------------------------
SB = readtable(fullfile(rd, 'sobol.csv'), 'TextType', 'char');
outs = {'Ageing_h', '(a) Ageing of the reference transformer'; 'Peak_kW', '(b) Daily feeder peak'};
TA = SB(strcmp(SB.Output, 'Ageing_h'), :);
[~, ord] = sort(TA.ST, 'ascend'); pars = TA.Parameter(ord); k = numel(pars);
[f, ax] = newfig(19, 8.0, 1, 2);
for o = 1:2
    T = SB(strcmp(SB.Output, outs{o, 1}), :);
    [~, ia] = ismember(pars, T.Parameter); T = T(ia, :);
    hold(ax(o), 'on');
    y = (1:k)';
    barh(ax(o), y + 0.18, max(T.ST, 0), 0.36, 'FaceColor', BLUE(5, :), 'EdgeColor', 'w', 'DisplayName', 'Total index S_{T}');
    barh(ax(o), y - 0.18, max(T.S1, 0), 0.36, 'FaceColor', BLUE(2, :), 'EdgeColor', 'w', 'DisplayName', 'First-order index S');
    errorbar(ax(o), T.ST, y + 0.18, T.ST - T.ST_low, T.ST_high - T.ST, 'horizontal', 'LineStyle', 'none', ...
        'Color', INK2, 'CapSize', 2, 'HandleVisibility', 'off');
    errorbar(ax(o), T.S1, y - 0.18, T.S1 - T.S1_low, T.S1_high - T.S1, 'horizontal', 'LineStyle', 'none', ...
        'Color', INK2, 'CapSize', 2, 'HandleVisibility', 'off');
    yticks(ax(o), 1:k);
    if o == 1, yticklabels(ax(o), pars); else, yticklabels(ax(o), {}); end
    xlim(ax(o), [0 1]); ylim(ax(o), [0.4 k + 0.6]);
    style(ax(o), 'Sobol index (-)', '', outs{o, 2});
end
lg = legend(ax(1), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8); lg.Layout.Tile = 'south';
save_fig(f, fd, 'fig16_sobol');

%% Fig 17: harmonics extensions ------------------------------------------------------
X = load(fullfile(rd, 'pq_extensions.mat')); X = X.X;
IE = readtable(fullfile(rd, 'pq_iec.csv'), 'TextType', 'char');
DV = readtable(fullfile(rd, 'pq_diversity.csv'), 'TextType', 'char');
BG = readtable(fullfile(rd, 'pq_background.csv'), 'TextType', 'char');
[f, ax] = newfig(19, 7.8, 1, 3);
cs = {'A 60 V', 'Charger A, 60 V pack'; 'A 48 V', 'Charger A, 48 V pack'; 'B (PFC)', 'Charger B (PFC)'};
hs = 3:2:15; Yh = zeros(numel(hs), 3); P = zeros(1, 3);
for j = 1:3
    T = IE(strcmp(IE.Charger, cs{j, 1}), :); [~, im] = max(T.Pdc_W);
    fn = matlab.lang.makeValidName(sprintf('%s_%d', cs{j, 1}, T.Pdc_W(im)));
    Yh(:, j) = X.iec.(fn).Ih(hs); lim = X.iec.(fn).lim; P(j) = T.Pgrid_W(im);
end
bh = bar(ax(1), hs, Yh, 'grouped', 'BarWidth', 0.9, 'EdgeColor', 'w');
for j = 1:3, bh(j).FaceColor = C(j, :); bh(j).DisplayName = sprintf('%s (%.0f W)', cs{j, 2}, P(j)); end
hold(ax(1), 'on');
plot(ax(1), hs, lim(hs), 'k_', 'MarkerSize', 14, 'LineWidth', 1.5, 'Color', INK, 'DisplayName', 'IEC 61000-3-2 Class A limit');
xticks(ax(1), hs);
style(ax(1), 'Harmonic order', 'Harmonic current (A rms)', '(a) Single charger vs IEC 61000-3-2');
lg = legend(ax(1), 'NumColumns', 2, 'Box', 'off', 'FontSize', 8); lg.Layout.Tile = 'south';
vs = {'identical', 'Identical chargers A'; 'diverse', 'Diverse chargers A'; 'diverse + 30 % SMPS', 'Diverse A + 30 % SMPS'};
hold(ax(2), 'on');
for j = 1:3
    q = DV(strcmp(DV.Variant, vs{j, 1}), :);
    plot(ax(2), q.N, q.THDi_pct, LS{j}, 'Color', C(j, :), 'Marker', MK{j}, 'MarkerFaceColor', C(j, :), ...
        'MarkerSize', 4, 'LineWidth', 1.4, 'DisplayName', vs{j, 2});
end
xticks(ax(2), unique(DV.N)); ylim(ax(2), [0 60]);
style(ax(2), 'Chargers in the garage N', 'Garage current THD (%)', '(b) Charger diversity');
legend(ax(2), 'Location', 'south', 'Box', 'off', 'FontSize', 8);
Yb = [BG.THDi_tr_bgOnly_pct BG.THDi_tr_chargersOnly_pct BG.THDi_tr_both_pct];
bb = bar(ax(3), 1:height(BG), Yb, 'grouped', 'BarWidth', 0.85, 'EdgeColor', 'w');
nmB = {'Nonlinear base load only', sprintf('%d chargers A only', max(pq_config().Nlist)), 'Both'};
for j = 1:3, bb(j).FaceColor = BLUE(2*j, :); bb(j).DisplayName = nmB{j}; end
xticks(ax(3), 1:height(BG)); xticklabels(ax(3), compose('%.0f %%', BG.NonlinearShare_pct));
style(ax(3), 'Nonlinear share of the base load', 'Transformer current THD (%)', '(c) Background distortion');
legend(ax(3), 'Location', 'northwest', 'Box', 'off', 'FontSize', 8); ylim(ax(3), [0 1.5*max(Yb(:))]);
save_fig(f, fd, 'fig17_harmonics');

%% Fig 18: realisable strategies and charging taper ---------------------------------
S = readtable(fullfile(rd, 'mc_summary_strat.csv'), 'TextType', 'char');
st = {'S1', 'S2', 'S2b', 'S3', 'S4', 'S4FE', 'S5'}; stl = {'S1', 'S2', 'S2b', 'S3', 'S4', 'S4-FE', 'S5'};
te = {'LA', 'LI'}; tl = {'All lead-acid', 'All Li-ion'};
g = @(pen, t, s, c) S.(c)(S.Penetration_pct == pen & strcmp(S.Technology, t) & strcmp(S.Strategy, s));
pb = g(0, 'LA', 'S1', 'Ppeak_kW_mean');
Yp = zeros(7, 2); Yu = Yp;
for j = 1:2
    for k = 1:7
        Yp(k, j) = 100*(g(100, te{j}, st{k}, 'Ppeak_kW_mean')/pb - 1);
        Yu(k, j) = g(100, te{j}, st{k}, 'pctUnserved_mean');
    end
end
[f, ax] = newfig(19, 6.8, 1, 3);
b1 = bar(ax(1), 1:7, Yp, 'grouped', 'BarWidth', 0.85, 'EdgeColor', 'w');
b2 = bar(ax(2), 1:7, Yu, 'grouped', 'BarWidth', 0.85, 'EdgeColor', 'w');
for j = 1:2
    b1(j).FaceColor = TC(j, :); b1(j).DisplayName = tl{j};
    b2(j).FaceColor = TC(j, :); b2(j).DisplayName = tl{j};
end
for a = ax(1:2), xticks(a, 1:7); xticklabels(a, stl); end
style(ax(1), 'Strategy', 'Feeder peak increase (%)', '(a) Peak, \alpha = 100 %');
style(ax(2), 'Strategy', 'Unserved energy (%)', '(b) Unserved charging energy');
lg = legend(ax(1), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8); lg.Layout.Tile = 'south';
TP = readtable(fullfile(rd, 'pq_taper.csv'));
soc = linspace(0, 1, 101);
e = interp1(E.taper.socPts, E.taper.ePts, soc);
gs = interp1(TP.Ecell_V, TP.Pgrid_rel, e, 'linear', 'extrap');
plot(ax(3), 100*soc, 100*gs, '-', 'Color', C(1, :), 'LineWidth', 1.5, 'DisplayName', 'Grid power (Simscape EMF sweep)');
style(ax(3), 'State of charge (%)', 'Grid power (% of design)', '(c) Lead-acid charging taper');
ylim(ax(3), [0 max(110, 100*max(gs) + 5)]);
save_fig(f, fd, 'fig18_strategies');
end
