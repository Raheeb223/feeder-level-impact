function ctx = mc_context(root, E, opts)
%MC_CONTEXT  Assemble everything simulate_day.m needs (no randomness here).
%   opts (optional): .Pscale, .arrShift, .depShift, .kTR, .months, .useHarm,
%   .baseShape ('orig' | 'res' | 'deNN', NN = share f in %), .Vsub, .tempMonths, .PhhPeak_kW,
%   .ipList/.itList/.isList
if nargin < 3, opts = struct(); end
ctx.E = E;
ctx.feeder = getf(opts, 'feeder', '33');
switch ctx.feeder
    case '33', ctx.net = ieee33_data();
    case '69', ctx.net = ieee69_data();
    otherwise, error('mc_context:feeder', 'unknown feeder %s', ctx.feeder);
end
B = load(fullfile(root, 'data', 'base_profiles.mat'));
ctx.Dnorm = B.Dnorm; ctx.Tamb = B.Tamb;
ctx.baseShape = getf(opts, 'baseShape', E.baseShape);
switch ctx.baseShape
    case 'orig'
    case 'res'
        RSf = load(fullfile(root, 'data', 'base_profiles_residential.mat'));
        ctx.Dnorm = RSf.RS.Dnorm;
    otherwise
        assert(~isempty(regexp(ctx.baseShape, '^de\d+$', 'once')), 'mc_context:shape', ...
            'unknown base shape %s', ctx.baseShape);
        DEf = load(fullfile(root, 'data', 'base_profiles_deembedded.mat'));
        fr = str2double(ctx.baseShape(3:end));         % share f in % (de25, de50, de75, de100)
        j = find(abs(100*DEf.DE.sweepFrac - fr) < 1e-9, 1);
        assert(~isempty(j), 'mc_context:shape', 'no de-embedded shape for f = %g %%', fr);
        ctx.Dnorm = DEf.DE.DnormSweep{j};
end
% vehicles per bus at 100 % penetration (households from bus peak load)
ctx.N100 = round(E.rho100 * ctx.net.P / getf(opts, 'PhhPeak_kW', E.PhhPeak_kW));
ctx.N100(1) = 0;
% reference (most heavily loaded) load point: largest N100, ties -> remotest bus
cand = find(ctx.N100 == max(ctx.N100));
ctx.refBus = cand(end);
kTR = getf(opts, 'kTR', E.kTR);
ctx.Srated = kTR * sqrt(ctx.net.P.^2 + ctx.net.Q.^2);    % kVA
ctx.Srated(1) = inf;
ctx.trP = E.tr;
ctx.Pscale = getf(opts, 'Pscale', 1.0);
ctx.arrShift = getf(opts, 'arrShift', 0.0);
ctx.depShift = getf(opts, 'depShift', 0.0);
ctx.Vsub = getf(opts, 'Vsub', E.Vsub);
cfg = pq_config();
ctx.zT = abs(2*cfg.trR + 2j*cfg.trX);                     % pu, distribution transformer impedance
ctx.krGrid = E.krGrid;
ctx.rT = 2*cfg.trR; ctx.xT = 2*cfg.trX;                     % transformer R, X (pu)
ctx.Rlv = E.lv.len_km * E.lv.r_ohm_km; ctx.Xlv = E.lv.len_km * E.lv.x_ohm_km;   % ohm
ctx.tempOffset = getf(opts, 'tempOffset', 0);
ctx.useTaper = getf(opts, 'taper', false);
if ctx.useTaper
    TT = readtable(fullfile(root, 'results', 'pq_taper.csv'));
    ctx.tap = struct('e', TT.Ecell_V(:)', 'g', TT.Pgrid_rel(:)', 'socPts', E.taper.socPts, 'ePts', E.taper.ePts);
end
months = getf(opts, 'months', 1:12);
dates = datetime(2023,1,1) + days(0:364);
ctx.dayPool = find(ismember(month(dates), months));
ctx.useHarm = getf(opts, 'useHarm', false);
% optional: replace ambient by the mean diurnal profile of given months
tm = getf(opts, 'tempMonths', []);
if ~isempty(tm)
    prof = mean(B.Tamb(ismember(month(dates), tm), :), 1);
    ctx.Tamb = repmat(prof, 365, 1);
end
ctx.ipList = getf(opts, 'ipList', 1:numel(E.pens));
ctx.itList = getf(opts, 'itList', 1:numel(E.techs));
ctx.isList = getf(opts, 'isList', 1:numel(E.strats));
hf = fullfile(root, 'results', 'pq_harmonic_ratios.mat');
if ctx.useHarm
    H = load(hf);
    ctx.harm = H.harm;
end
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
