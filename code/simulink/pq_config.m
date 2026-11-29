function cfg = pq_config(Str)
%PQ_CONFIG  Parameters of the Simulink power-quality (charger cluster) study.
%   Str : transformer rating (VA); default = equivalent transformer of the
%         most heavily loaded IEEE 33-bus load point (bus 24/25), see Phase 4.
%   Every value is either cited in the paper or listed in assumptions.csv.
if nargin < 1 || isempty(Str), Str = 465e3; end
cfg.seed   = 2026;
cfg.Ts     = 10e-6;       % s, discrete step (100 kHz) - resolves up to 50th harmonic
cfg.TstopA = 0.30;        % s
cfg.TstopB = 0.60;        % s (PFC voltage loop needs longer to settle)
cfg.Tstop  = cfg.TstopA;
cfg.Twin   = 0.10;        % s, analysis window = last 5 cycles at 50 Hz
cfg.f      = 50;
% MV source and transformer (ASSUMPTION: typical 11 kV urban distribution)
cfg.Ssc    = 250e6;       % VA, 11 kV short-circuit level
cfg.XR     = 7;
cfg.Str    = Str;         % VA
cfg.trR    = 0.007;       % pu per winding  -> R_total = 1.4 %
cfg.trX    = 0.021;       % pu per winding  -> X_total = 4.2 %, |z| ~ 4.4 %
% linear base load on the same transformer while the garage charges
cfg.loadFrac = 0.60;      % fraction of rating (night-time loading)
cfg.pfBase = 0.90;
cfg.Pbase  = cfg.loadFrac*Str*cfg.pfBase;
cfg.Qbase  = cfg.loadFrac*Str*sqrt(1-cfg.pfBase^2);
% LV service cable to the garage, 50 m, per conductor (phase and neutral)
cfg.Rcable = 0.016;       % ohm
cfg.Lcable = 13e-6;       % H
% battery population
cfg.share60V = 0.5;       % share of 60 V packs (rest 48 V)
cfg.EcellMin = 2.05;      % V/cell internal EMF while charging (lead-acid)
cfg.EcellMax = 2.25;
% Charger A: line-frequency transformer + diode bridge + DC inductor
cfg.chA.f = 50; cfg.chA.Sbase = 1500; cfg.chA.Rpu = 0.03; cfg.chA.Xpu = 0.03;
cfg.chA.RmLm = [40 200];   % pu magnetising branch (~2.5 % core loss)
cfg.chA.Rint = 0.06; cfg.chA.Ldc = 1e-3; cfg.chA.Vf = 0.8; cfg.chA.Ron = 0.01;
cfg.chA.PdcMin = 700; cfg.chA.PdcMax = 1000;     % W into battery
% Charger B: averaged boost-PFC with DC-link voltage loop (~10 Hz bandwidth)
cfg.chB.eta = 0.92; cfg.chB.C = 470e-6; cfg.chB.Vref = 400;
cfg.chB.Kp = 2.4e-4; cfg.chB.Ki = 3.8e-3;
cfg.chB.PdcMin = 900; cfg.chB.PdcMax = 1300;     % W into battery
cfg.chB.Cx = 1e-6; cfg.chB.Rx = 0.5;              % EMI X-capacitor, damping
cfg.Nlist = [5 10 20 40 60];   % 60 ~ max. simultaneous chargers at the reference bus (Phase 4)
% ---- revision R1 extensions (run_pq_extensions.m); all ASSUMPTION unless stated
cfg.NlistExt   = [5 20 60];      % cluster sizes for the diversity study
cfg.mixCshare  = 0.30;           % share of non-PFC switch-mode (type C) chargers
cfg.chC.eta    = 0.88;           % type-C charger efficiency
cfg.bgShares   = [0.3 0.5];      % share of the night base load that is nonlinear
cfg.nl.Rs      = 0.5;            % ohm, input filter / wiring resistance of a rectifier load
cfg.nl.Ls      = 1e-3;           % H, input filter / wiring inductance
cfg.nl.CperW   = 1e-6;           % F per W, bulk capacitance of capacitor-input rectifiers
cfg.nl.VdcFrac = 0.90;           % DC voltage / peak AC voltage
cfg.EcellSweep = 2.00:0.05:2.45; % V/cell, EMF sweep for the charging taper
cfg.EcellDesign = 2.15;          % V/cell, design EMF of charger A in the sweep
cfg.iecPdcA = [700 850 1000];   % W, charger-A ratings for the IEC 61000-3-2 test
cfg.iecPdcB = [900 1100 1300];  % W, charger-B ratings for the IEC 61000-3-2 test
end
