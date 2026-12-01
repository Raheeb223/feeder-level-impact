function verify_simscape(root, part)
%VERIFY_SIMSCAPE  Checks of the saved Simscape garage models (does not change any result).
%  1 connections   : unconnected ports in every saved model
%  2 reproduction  : every saved garage model is simulated again and compared with pq_v2_clusters.csv
%  3 Kirchhoff     : ia+ib+ic+in of the garage feeder
%  4 numerics      : half the time step, double the simulated time
%  5 network       : LV voltage without chargers against OpenDSS; three-phase short circuit against the calculated Isc
%  Output: results/v2/simscape_verification.csv
if nargin < 2, part = 'all'; end
if nargin < 1 || isempty(root), root = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
addpath(fullfile(root, 'code')); addpath(fullfile(root, 'code', 'simulink'));
warning('off', 'all');
S = load(fullfile(root, 'results', 'v2', 'pq_v2.mat')); cfg0 = S.cfg0; J = S.J;
T = readtable(fullfile(root, 'results', 'v2', 'pq_v2_clusters.csv'));
mdir = fullfile(root, 'code', 'simulink', 'models_v2'); vdir = fullfile(root, 'results', 'v2', 'simulink');
R = {};
    function add(chk, name, q, val, ref)
        R(end+1, :) = {chk, name, q, val, ref, 100*(val-ref)/max(abs(ref), 1e-12)};
        fprintf('%-13s %-10s %-22s %12.5g  ref %12.5g\n', chk, name, q, val, ref);
    end
if strcmp(part, 'net'), network(); return, end
f = dir(fullfile(mdir, '*.slx'));
for k = 1:numel(f)
    [~, n] = fileparts(f(k).name); load_system(fullfile(mdir, f(k).name)); m = bdroot(gcs); m = n;
    blk = find_system(m, 'SearchDepth', 1, 'Type', 'block'); bad = {};
    for b = 1:numel(blk)
        pc = get_param(blk{b}, 'PortConnectivity'); ph = get_param(blk{b}, 'PortHandles');
        h = [ph.Inport ph.Outport ph.LConn ph.RConn];
        for p = h
            if get_param(p, 'Line') == -1, bad{end+1} = blk{b}; end %#ok<AGROW>
        end
    end
    add('connections', n, 'unconnected ports', numel(bad), 0);
    if ~isempty(bad), disp(unique(bad)); end
    br = find_system(m, 'MaskType', 'Universal Bridge');
    for b = 1:numel(br)
        if str2double(get_param(br{b}, 'ForwardVoltage')) ~= cfg0.chA.Vf, add('diode drop', n, 'ForwardVoltage (V)', str2double(get_param(br{b}, 'ForwardVoltage')), cfg0.chA.Vf); end
    end
    add('diode drop', n, 'bridges checked', numel(br), numel(br));
    close_system(m, 0);
end
cases = T.Case;
for c = 1:numel(cases)
    veh = read_veh(fullfile(vdir, ['veh_' cases{c} '.csv'])); cfg = cfg0; cfg.veh = veh;
    if any(veh.type == 'B'), cfg.Tstop = cfg.TstopB; else, cfg.Tstop = cfg.TstopA; end
    n = ['garage_' cases{c}]; load_system(fullfile(mdir, [n '.slx']));
    out = sim(n); close_system(n, 0);
    info = struct('N', numel(veh.phase), 'type', cases{c}(1), 'tyi', veh.type(:), 'E', veh.E(:), 'Pdc', veh.Pdc(:));
    M = pq_metrics(out, cfg, info);
    add('reproduction', cases{c}, 'Pgrid_kW', M.Pgarage_kW, T.Pgrid_kW(c));
    add('reproduction', cases{c}, 'THDi_pct', M.THDi, T.THDi_pct(c));
    add('reproduction', cases{c}, 'PF', M.PF, T.PF(c));
    add('reproduction', cases{c}, 'Ineutral_A', M.Ineutral_rms, T.Ineutral_A(c));
    add('reproduction', cases{c}, 'Efficiency', M.eta, T.Efficiency(c));
    s = double(out.get('iga')) + double(out.get('igb')) + double(out.get('igc')) + double(out.get('ign'));
    add('Kirchhoff', cases{c}, 'max|sum i| (A)', max(abs(s)), 0);
end
for c = {'MIX_N10', 'A_N10', 'B_N10'}
    veh = read_veh(fullfile(vdir, ['veh_' c{1} '.csv'])); i = strcmp(cases, c{1});
    for v = 1:2
        cfg = cfg0; cfg.veh = veh;
        if any(veh.type == 'B'), cfg.Tstop = cfg.TstopB; else, cfg.Tstop = cfg.TstopA; end
        if v == 1, cfg.Ts = cfg.Ts/2; lab = 'half step'; else, cfg.Tstop = 2*cfg.Tstop; lab = 'double time'; end
        [mdl, info] = build_charger_cluster(numel(veh.phase), c{1}(1), cfg);
        out = sim(mdl); close_system(mdl, 0); M = pq_metrics(out, cfg, info);
        add(lab, c{1}, 'Pgrid_kW', M.Pgarage_kW, T.Pgrid_kW(i));
        add(lab, c{1}, 'THDi_pct', M.THDi, T.THDi_pct(i));
        add(lab, c{1}, 'I3_pct', M.Ih_pct(3), T.I3_pct(i));
        add(lab, c{1}, 'I5_pct', M.Ih_pct(5), T.I5_pct(i));
        add(lab, c{1}, 'Ineutral_A', M.Ineutral_rms, T.Ineutral_A(i));
        if any(veh.type == 'B') && ~strcmp(c{1}, 'MIX_N10')
            vd = double(out.get('vdc1')); nn = round(0.02/cfg.Ts);
            add(lab, c{1}, 'Vdc mean (V)', mean(vd(end-nn+1:end)), 400);
        end
    end
end
network();
writetable(cell2table(R, 'VariableNames', {'Check', 'Model', 'Quantity', 'Value', 'Reference', 'Diff_pct'}), fullfile(root, 'results', 'v2', 'simscape_verification.csv'));
disp done
    function network()
% network: no chargers
cfg = cfg0; cfg.veh = struct('phase', [], 'V', [], 'E', [], 'Pdc', [], 'type', '');
[mdl, ~] = build_charger_cluster(0, 'A', cfg); out = sim(mdl);
va = double(out.get('va')); va = va(end-round(0.1/cfg.Ts)+1:end);
add('network', 'no garage', 'V phase-n (V)', rms(va), J.Vgar_night_V);
close_system(mdl, 0);
% network: three-phase short circuit at the garage bus
cfg.Vsrc_pu = 1; cfg.Pbase = 1; cfg.Qbase = 1; cfg.Tstop = 0.6;
[mdl, ~] = build_charger_cluster(0, 'A', cfg);
for p = 'abc'
    r = add_block('sps_lib/Passives/Series RLC Branch', [mdl '/F' p]); set_param(r, 'BranchType', 'R', 'Resistance', '1e-4');
    a = get_param([mdl '/Ig_' p], 'PortHandles'); n = get_param([mdl '/Ig_n'], 'PortHandles'); h = get_param(r, 'PortHandles');
    add_line(mdl, a.RConn(1), h.LConn(1)); add_line(mdl, h.RConn(1), n.RConn(1));
end
out = sim(mdl); ia = double(out.get('iga')); ia = ia(end-round(0.1/cfg.Ts)+1:end); close_system(mdl, 0);
M0 = S.S.A_N10;
add('network', 'short circ.', 'Isc (A)', rms(ia), M0.Isc);
add('network', 'short circ.', 'Isc vs OpenDSS (A)', rms(ia), J.Isc_pcc_A);
    end
end

function veh = read_veh(f)
t = readtable(f, 'TextType', 'char');
veh.phase = t.phase; veh.V = t.V; veh.E = t.E; veh.Pdc = t.Pdc; veh.type = char(t.type)';
end
