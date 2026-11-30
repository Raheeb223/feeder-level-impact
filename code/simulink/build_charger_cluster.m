function [mdl, info] = build_charger_cluster(N, type, cfg, saveName)
%BUILD_CHARGER_CLUSTER  Programmatically build the charger-cluster PQ model.
%   [mdl, info] = build_charger_cluster(N, type, cfg, saveName)
%   N     : number of single-phase chargers (round-robin over phases a,b,c)
%   type  : 'A' = line-frequency transformer + diode bridge + DC inductor +
%                 battery (EMF + internal resistance), typical low-cost charger
%           'B' = active-PFC charger (averaged boost-PFC model with a DC-link
%                 voltage loop; input current = G(t)*v(t))
%   cfg   : struct from pq_config()
%   saveName : optional file name (.slx) to save the model.
%   Optional extensions (revision R1, all OFF unless cfg.ext is given):
%     cfg.ext.divA        : true -> charger-A diversity (leakage R,X x U(0.5,1.5),
%                           L_dc ~ U(0.5,3) mH), drawn from a separate stream
%     cfg.ext.mixC        : share of type-C chargers (non-PFC SMPS: diode bridge +
%                           bulk capacitor + DC load) in an 'A' cluster
%     cfg.ext.bgNL        : W of nonlinear background load (capacitor-input
%                           rectifiers: IPS chargers, LED drivers, SMPS), split
%                           equally over the three phases at the LV bus
%     cfg.ext.EcellDesign : V/cell used to design V2 of charger A (default: mean
%                           of EcellMin/EcellMax); used for the EMF sweep
%   The model is built only with new_system/add_block/add_line/set_param
%   (Specialized Power Systems library, Simscape Electrical).
%
%   Network: 11 kV source (short-circuit level cfg.Ssc, X/R cfg.XR)
%            -> Dyn11 11/0.415 kV transformer (cfg.Str)
%            -> LV bus with linear base load (cfg.Pbase, cfg.Qbase)
%            -> service cable (phase + neutral) -> garage bus with N chargers.

mdl = sprintf('cc_%s_N%d', type, N);
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl);
load_system('sps_lib');
set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', num2str(cfg.Ts), ...
    'StopTime', num2str(cfg.Tstop), 'ReturnWorkspaceOutputs', 'on', ...
    'SignalLogging', 'off', 'SaveOutput', 'off', 'SaveTime', 'off');
rs = RandStream('mt19937ar', 'Seed', cfg.seed + N + double(type));

% ---- powergui -----------------------------------------------------------
pg = add_block('sps_lib/powergui', [mdl '/powergui'], 'Position', [20 20 90 60]);
set_param(pg, 'SimulationMode', 'Discrete', 'SampleTime', num2str(cfg.Ts), ...
    'frequency', '50');

% ---- MV source --------------------------------------------------------------
src = add_block('sps_lib/Sources/Three-Phase Source', [mdl '/Grid11kV'], 'Position', [40 120 100 200]);
set_param(src, 'Voltage', num2str(11e3*getf(cfg, 'Vsrc_pu', 1)), 'Frequency', '50', 'InternalConnection', 'Yg', ...
    'NonIdealSource', 'on', 'SpecifyImpedance', 'on', ...
    'ShortCircuitLevel', num2str(cfg.Ssc), 'BaseVoltage', '11e3', 'XRratio', num2str(cfg.XR));

% ---- distribution transformer Dyn11 ------------------------------------------
tr = add_block('sps_lib/Power Grid Elements/Three-Phase Transformer (Two Windings)', ...
    [mdl '/DT_11_0p415kV'], 'Position', [180 115 260 205]);
set_param(tr, 'Winding1Connection', 'Delta (D11)', 'Winding2Connection', 'Yn', ...
    'NominalPower', sprintf('[%g 50]', cfg.Str), ...
    'Winding1', sprintf('[11e3 %g %g]', cfg.trR, cfg.trX), ...
    'Winding2', sprintf('[415 %g %g]', cfg.trR, cfg.trX), 'Rm', num2str(getf(cfg, 'trRm', 500)), ...
    'Lm', num2str(getf(cfg, 'trLm', 500)));
P = @(b) get_param(b, 'PortHandles');
for k = 1:3, al(mdl, P(src).RConn(k), P(tr).LConn(k)); end
gnd = add_block('sps_lib/Utilities/Ground', [mdl '/GndTr'], 'Position', [300 230 320 250]);
al(mdl, P(tr).RConn(4), P(gnd).LConn(1));

% ---- transformer LV current measurement + LV bus voltage ---------------------
ph = 'abc';
lvNode = zeros(1,3);
for k = 1:3
    cm = add_block('sps_lib/Sensors and Measurements/Current Measurement', ...
        sprintf('%s/It_%s', mdl, ph(k)), 'Position', [320 80+60*k 350 100+60*k]);
    al(mdl, P(tr).RConn(k), P(cm).LConn(1));
    lvNode(k) = P(cm).RConn(1);
    tw = add_block('simulink/Sinks/To Workspace', sprintf('%s/tw_it%s', mdl, ph(k)), ...
        'Position', [370 80+60*k 420 100+60*k]);
    set_param(tw, 'VariableName', ['it' ph(k)], 'SaveFormat', 'Array', 'SampleTime', '-1');
    al(mdl, P(cm).Outport(1), P(tw).Inport(1));
    vm = add_block('sps_lib/Sensors and Measurements/Voltage Measurement', ...
        sprintf('%s/Vlv_%s', mdl, ph(k)), 'Position', [450 100+60*k 480 120+60*k]);
    al(mdl, lvNode(k), P(vm).LConn(1));
    al(mdl, P(tr).RConn(4), P(vm).LConn(2));
    tw = add_block('simulink/Sinks/To Workspace', sprintf('%s/tw_v%s', mdl, ph(k)), ...
        'Position', [500 100+60*k 550 120+60*k]);
    set_param(tw, 'VariableName', ['v' ph(k)], 'SaveFormat', 'Array', 'SampleTime', '-1');
    al(mdl, P(vm).Outport(1), P(tw).Inport(1));
end

% ---- linear base load at the LV bus ------------------------------------------
bl = add_block('sps_lib/Passives/Three-Phase Series RLC Load', [mdl '/BaseLoad'], ...
    'Position', [380 330 440 390]);
set_param(bl, 'Configuration', 'Y (grounded)', 'NominalVoltage', '415', ...
    'NominalFrequency', '50', 'ActivePower', num2str(cfg.Pbase), ...
    'InductivePower', num2str(cfg.Qbase), 'CapacitivePower', '0');
for k = 1:3, al(mdl, lvNode(k), P(bl).LConn(k)); end
ext = struct(); if isfield(cfg, 'ext'), ext = cfg.ext; end
rs2 = RandStream('mt19937ar', 'Seed', cfg.seed + 7777 + N);   % extension draws only
if isfield(ext, 'bgNL') && ext.bgNL > 0
    for k = 1:3
        add_cap_rectifier(mdl, sprintf('BgNL_%s', ph(k)), lvNode(k), P(tr).RConn(4), ...
            ext.bgNL/3, cfg, [300 + 200*k, 440]);
    end
end

% ---- service cable to the garage (3 phases + neutral) ------------------------
gNode = zeros(1,4);   % garage bus a,b,c,n
names = {'a','b','c','n'};
for k = 1:4
    cb = add_block('sps_lib/Passives/Series RLC Branch', sprintf('%s/Cable_%s', mdl, names{k}), ...
        'Position', [620 100+70*k 660 120+70*k]);
    set_param(cb, 'BranchType', 'RL', 'Resistance', num2str(cfg.Rcable), ...
        'Inductance', num2str(cfg.Lcable));
    if k <= 3, al(mdl, lvNode(k), P(cb).LConn(1));
    else,      al(mdl, P(tr).RConn(4), P(cb).LConn(1)); end
    cm = add_block('sps_lib/Sensors and Measurements/Current Measurement', ...
        sprintf('%s/Ig_%s', mdl, names{k}), 'Position', [690 100+70*k 720 120+70*k]);
    al(mdl, P(cb).RConn(1), P(cm).LConn(1));
    gNode(k) = P(cm).RConn(1);
    tw = add_block('simulink/Sinks/To Workspace', sprintf('%s/tw_ig%s', mdl, names{k}), ...
        'Position', [740 100+70*k 790 120+70*k]);
    set_param(tw, 'VariableName', ['ig' names{k}], 'SaveFormat', 'Array', 'SampleTime', '-1');
    al(mdl, P(cm).Outport(1), P(tw).Inport(1));
end
% The neutral-current measurement is oriented transformer -> garage; the
% neutral current returning from the chargers is therefore -ign.

% ---- chargers ------------------------------------------------------------------
info.phase = zeros(N,1); info.E = zeros(N,1); info.Vclass = zeros(N,1);
info.Pdc = zeros(N,1); info.V2 = zeros(N,1);
for i = 1:N
    kph = mod(i-1, 3) + 1;
    if isfield(cfg, 'veh'), kph = cfg.veh.phase(i); end
    info.phase(i) = kph;
    x0 = 940 + 420*floor((i-1)/10); y0 = 60 + 240*mod(i-1, 10);
    isHigh = rs.rand() < cfg.share60V;                      % 60 V vs 48 V pack
    info.Vclass(i) = 48 + 12*isHigh;
    ncell = info.Vclass(i)/2;                               % 2 V lead-acid cells
    info.E(i) = ncell * (cfg.EcellMin + (cfg.EcellMax - cfg.EcellMin)*rs.rand());
    if type == 'A', pr0 = cfg.chA; else, pr0 = cfg.chB; end
    info.Pdc(i) = pr0.PdcMin + (pr0.PdcMax - pr0.PdcMin)*rs.rand();
    if isfield(cfg, 'veh')                                  % v2: explicit garage vehicles
        info.Vclass(i) = cfg.veh.V(i); ncell = info.Vclass(i)/2;
        info.E(i) = cfg.veh.E(i); info.Pdc(i) = cfg.veh.Pdc(i);
    end
    pre = sprintf('%s/Ch%02d_', mdl, i);
    tyi = type;
    if isfield(cfg, 'veh'), tyi = cfg.veh.type(i); end
    % charger 1 stays type A (its input current is logged)
    if type == 'A' && i > 1 && isfield(ext, 'mixC') && rs2.rand() < ext.mixC, tyi = 'C'; end
    info.tyi(i,1) = tyi;
    chA = cfg.chA;
    if isfield(ext, 'divA') && ext.divA
        chA.Rpu = cfg.chA.Rpu * (0.5 + rs2.rand()); chA.Xpu = cfg.chA.Xpu * (0.5 + rs2.rand());
        chA.Ldc = 0.5e-3 + 2.5e-3*rs2.rand();
    end
    if tyi == 'C'
        add_cap_rectifier(mdl, sprintf('Ch%02d_C', i), gNode(kph), gNode(4), ...
            info.Pdc(i)/cfg.chC.eta, cfg, [x0 y0]);
    elseif tyi == 'A'
        % design secondary voltage for the nominal EMF of its class
        if isfield(ext, 'EcellDesign'), Enom = ncell * ext.EcellDesign;
        else, Enom = ncell * 0.5*(cfg.EcellMin + cfg.EcellMax); end
        V2 = design_chargerA(Enom, info.Pdc(i), chA);
        info.V2(i) = V2;
        lt = add_block('sps_lib/Power Grid Elements/Linear Transformer', [pre 'LFT'], ...
            'Position', [x0 y0 x0+40 y0+50]);
        set_param(lt, 'ThreeWindings', 'off', 'UNITS', 'pu', ...
            'NominalPower', sprintf('[%g 50]', chA.Sbase), ...
            'winding1', sprintf('[230 %g %g]', chA.Rpu, chA.Xpu), ...
            'winding2', sprintf('[%g %g %g]', V2, chA.Rpu, chA.Xpu), ...
            'RmLm', mat2str(chA.RmLm));
        if i == 1   % charger 1: route through a current measurement (logged)
            cm1 = add_block('sps_lib/Sensors and Measurements/Current Measurement', [pre 'Iac'], ...
                'Position', [x0-60 y0+5 x0-30 y0+25]);
            al(mdl, gNode(kph), P(cm1).LConn(1));
            al(mdl, P(cm1).RConn(1), P(lt).LConn(1));
            tw = add_block('simulink/Sinks/To Workspace', [pre 'tw'], ...
                'Position', [x0-70 y0+60 x0-20 y0+80]);
            set_param(tw, 'VariableName', 'ich1', 'SaveFormat', 'Array', 'SampleTime', '-1');
            al(mdl, P(cm1).Outport(1), P(tw).Inport(1));
        else
            al(mdl, gNode(kph), P(lt).LConn(1));
        end
        al(mdl, gNode(4), P(lt).LConn(2));
        brg = add_block('sps_lib/Power Electronics/Universal Bridge', [pre 'Bridge'], ...
            'Position', [x0+90 y0 x0+130 y0+50]);
        set_param(brg, 'Arms', '2', 'Device', 'Diodes', 'Ron', num2str(cfg.chA.Ron), ...
            'ForwardVoltages', sprintf('[%g 0]', cfg.chA.Vf), 'SnubberResistance', '1e5', ...
            'SnubberCapacitance', 'inf');
        al(mdl, P(lt).RConn(1), P(brg).LConn(1));
        al(mdl, P(lt).RConn(2), P(brg).LConn(2));
        rl = add_block('sps_lib/Passives/Series RLC Branch', [pre 'Ldc'], ...
            'Position', [x0+170 y0-10 x0+210 y0+10]);
        set_param(rl, 'BranchType', 'RL', 'Resistance', num2str(chA.Rint), ...
            'Inductance', num2str(chA.Ldc));
        al(mdl, P(brg).RConn(1), P(rl).LConn(1));
        bat = add_block('sps_lib/Sources/DC Voltage Source', [pre 'BatEMF'], ...
            'Position', [x0+300 y0+10 x0+330 y0+60]);
        set_param(bat, 'Amplitude', num2str(info.E(i)));
        % DC current measurement (battery charging current) for efficiency
        cdc = add_block('sps_lib/Sensors and Measurements/Current Measurement', [pre 'Idc'], ...
            'Position', [x0+240 y0-15 x0+270 y0+5]);
        twd = add_block('simulink/Sinks/To Workspace', [pre 'twdc'], ...
            'Position', [x0+240 y0+80 x0+290 y0+100]);
        set_param(twd, 'VariableName', sprintf('idc%02d', i), 'SaveFormat', 'Array', 'SampleTime', '-1');
        al(mdl, P(cdc).Outport(1), P(twd).Inport(1));
        al(mdl, P(rl).RConn(1), P(cdc).LConn(1));
        % SPS DC Voltage Source: LConn = '-', RConn = '+'
        al(mdl, P(cdc).RConn(1), P(bat).RConn(1));
        al(mdl, P(bat).LConn(1), P(brg).RConn(2));
    else
        % ---- averaged active-PFC charger -----------------------------------
        % boost-inductor current = G(t)*|v|  <=>  AC input current = G(t)*v
        % DC link: C dv/dt = (eta*p_in - Pout)/v ; G = G0 + PI(Vref - v)
        Pin = info.Pdc(i)/cfg.chB.eta;
        G0 = Pin/230^2;
        vm = add_block('sps_lib/Sensors and Measurements/Voltage Measurement', [pre 'Vin'], ...
            'Position', [x0 y0 x0+30 y0+30]);
        al(mdl, gNode(kph), P(vm).LConn(1));
        al(mdl, gNode(4), P(vm).LConn(2));
        ud = add_block('simulink/Discrete/Unit Delay', [pre 'UD'], 'Position', [x0+60 y0 x0+90 y0+30]);
        set_param(ud, 'SampleTime', num2str(cfg.Ts));
        al(mdl, P(vm).Outport(1), P(ud).Inport(1));
        % DC-link voltage integrator  v(k+1) = v(k) + Ts*(eta*p - Pout)/(C v)
        mx = add_block('simulink/Signal Routing/Mux', [pre 'Mux'], 'Inputs', '2', ...
            'Position', [x0+135 y0+80 x0+140 y0+110]);
        fc = add_block('simulink/User-Defined Functions/Fcn', [pre 'dvdt'], ...
            'Position', [x0+170 y0+80 x0+240 y0+110]);
        set_param(fc, 'Expr', sprintf('(%g*u(1)-%g)/(%g*u(2))', cfg.chB.eta, info.Pdc(i), cfg.chB.C));
        vi = add_block('simulink/Discrete/Discrete-Time Integrator', [pre 'Vdc'], ...
            'Position', [x0+270 y0+80 x0+310 y0+110]);
        set_param(vi, 'gainval', '1.0', 'InitialCondition', num2str(cfg.chB.Vref), ...
            'SampleTime', num2str(cfg.Ts));
        % PI controller
        ref = add_block('simulink/Sources/Constant', [pre 'Vref'], 'Value', num2str(cfg.chB.Vref), ...
            'Position', [x0+350 y0+140 x0+380 y0+160]);
        se = add_block('simulink/Math Operations/Sum', [pre 'Err'], 'Inputs', '+-', ...
            'Position', [x0+290 y0+140 x0+310 y0+160]);
        kp = add_block('simulink/Math Operations/Gain', [pre 'Kp'], 'Gain', num2str(cfg.chB.Kp), ...
            'Position', [x0+200 y0+130 x0+230 y0+150]);
        ki = add_block('simulink/Discrete/Discrete-Time Integrator', [pre 'Ki'], ...
            'gainval', num2str(cfg.chB.Ki), 'SampleTime', num2str(cfg.Ts), ...
            'Position', [x0+200 y0+165 x0+230 y0+190]);
        g0 = add_block('simulink/Sources/Constant', [pre 'G0'], 'Value', num2str(G0), ...
            'Position', [x0+200 y0+220 x0+230 y0+240]);
        sg = add_block('simulink/Math Operations/Sum', [pre 'G'], 'Inputs', '+++', ...
            'Position', [x0+140 y0+150 x0+160 y0+230]);
        pr = add_block('simulink/Math Operations/Product', [pre 'iref'], ...
            'Position', [x0+130 y0 x0+160 y0+30]);
        pp = add_block('simulink/Math Operations/Product', [pre 'pin'], ...
            'Position', [x0+70 y0+80 x0+100 y0+110]);
        cs = add_block('sps_lib/Sources/Controlled Current Source', [pre 'Iin'], ...
            'Position', [x0+200 y0-5 x0+230 y0+35]);
        set_param(cs, 'Initialize', 'off');
        al(mdl, P(ud).Outport(1), P(pr).Inport(1));
        al(mdl, P(sg).Outport(1), P(pr).Inport(2));
        al(mdl, P(pr).Outport(1), P(cs).Inport(1));
        al(mdl, P(ud).Outport(1), P(pp).Inport(1));
        al(mdl, P(pr).Outport(1), P(pp).Inport(2));
        al(mdl, P(pp).Outport(1), P(mx).Inport(1));
        al(mdl, P(vi).Outport(1), P(mx).Inport(2));
        al(mdl, P(mx).Outport(1), P(fc).Inport(1));
        al(mdl, P(fc).Outport(1), P(vi).Inport(1));
        al(mdl, P(ref).Outport(1), P(se).Inport(1));
        al(mdl, P(vi).Outport(1), P(se).Inport(2));
        al(mdl, P(se).Outport(1), P(kp).Inport(1));
        al(mdl, P(se).Outport(1), P(ki).Inport(1));
        al(mdl, P(kp).Outport(1), P(sg).Inport(1));
        al(mdl, P(ki).Outport(1), P(sg).Inport(2));
        al(mdl, P(g0).Outport(1), P(sg).Inport(3));
        % current source: positive current flows from the phase node into
        % the block and returns to the neutral node (absorbs power)
        al(mdl, gNode(kph), P(cs).LConn(1));
        al(mdl, P(cs).RConn(1), gNode(4));
        % EMI-filter X-capacitor (with series damping resistance) across the input
        xc = add_block('sps_lib/Passives/Series RLC Branch', [pre 'Xcap'], ...
            'Position', [x0+270 y0-5 x0+290 y0+35]);
        set_param(xc, 'BranchType', 'RC', 'Resistance', num2str(cfg.chB.Rx), ...
            'Capacitance', num2str(cfg.chB.Cx));
        al(mdl, gNode(kph), P(xc).LConn(1));
        al(mdl, P(xc).RConn(1), gNode(4));
        if i == 1
            tw = add_block('simulink/Sinks/To Workspace', [pre 'tw'], ...
                'Position', [x0+170 y0+45 x0+220 y0+65]);
            set_param(tw, 'VariableName', 'ich1', 'SaveFormat', 'Array', 'SampleTime', '-1');
            al(mdl, P(pr).Outport(1), P(tw).Inport(1));
            tw2 = add_block('simulink/Sinks/To Workspace', [pre 'twvdc'], ...
                'Position', [x0+350 y0+85 x0+400 y0+105]);
            set_param(tw2, 'VariableName', 'vdc1', 'SaveFormat', 'Array', 'SampleTime', '-1');
            al(mdl, P(vi).Outport(1), P(tw2).Inport(1));
        end
    end
end
info.N = N; info.type = type;
info.trRm = getf(cfg, 'trRm', 500); info.trLm = getf(cfg, 'trLm', 500);
if ~isfield(info, 'tyi'), info.tyi = repmat(type, N, 1); end
if nargin >= 4 && ~isempty(saveName)
    save_system(mdl, saveName);
end
end

function add_cap_rectifier(mdl, name, nodeP, nodeN, Pin, cfg, pos)
%ADD_CAP_RECTIFIER  Single-phase capacitor-input diode rectifier (front end of
%   non-PFC switch-mode supplies, LED drivers and inverter/IPS battery chargers):
%   series R-L (input filter / wiring), diode bridge, bulk capacitor and a resistive
%   DC load sized for the input power Pin (W) at the nominal DC voltage.
%   Parameters: cfg.nl (ASSUMPTION values set in pq_config / run_pq_extensions).
P = @(b) get_param(b, 'PortHandles');
x0 = pos(1); y0 = pos(2);
nl = cfg.nl;
ls = add_block('sps_lib/Passives/Series RLC Branch', [mdl '/' name '_Lin'], 'Position', [x0 y0 x0+30 y0+20]);
set_param(ls, 'BranchType', 'RL', 'Resistance', num2str(nl.Rs), 'Inductance', num2str(nl.Ls));
br = add_block('sps_lib/Power Electronics/Universal Bridge', [mdl '/' name '_Br'], 'Position', [x0+40 y0 x0+80 y0+50]);
set_param(br, 'Arms', '2', 'Device', 'Diodes', 'Ron', '0.01', 'ForwardVoltages', '[0.8 0]', ...
    'SnubberResistance', '1e5', 'SnubberCapacitance', 'inf');
Cb = max(nl.CperW * Pin, 10e-6);
cc = add_block('sps_lib/Passives/Series RLC Branch', [mdl '/' name '_C'], 'Position', [x0+120 y0 x0+140 y0+30]);
set_param(cc, 'BranchType', 'C', 'Capacitance', num2str(Cb));
Vdc = sqrt(2)*230*nl.VdcFrac;
rl = add_block('sps_lib/Passives/Series RLC Branch', [mdl '/' name '_R'], 'Position', [x0+190 y0 x0+210 y0+30]);
set_param(rl, 'BranchType', 'R', 'Resistance', num2str(Vdc^2/Pin));
al(mdl, nodeP, P(ls).LConn(1));
al(mdl, P(ls).RConn(1), P(br).LConn(1));
al(mdl, nodeN, P(br).LConn(2));
al(mdl, P(br).RConn(1), P(cc).LConn(1));
al(mdl, P(cc).RConn(1), P(br).RConn(2));
al(mdl, P(br).RConn(1), P(rl).LConn(1));
al(mdl, P(rl).RConn(1), P(br).RConn(2));
end

function v = getf(s, f, d)
%GETF  Field f of struct s, or default d.
if isfield(s, f), v = s.(f); else, v = d; end
end

function al(mdl, a, b)
%AL  add_line; smart autorouting only when the diagram is exported for a figure
%   (export_simulink_figures sets the flag). Routing changes only the drawing; it is
%   off for the simulations, where it is slow for large clusters.
if isappdata(0, 'slAutoroute') && getappdata(0, 'slAutoroute')
    add_line(mdl, a, b, 'autorouting', 'smart');
else
    add_line(mdl, a, b);
end
end
