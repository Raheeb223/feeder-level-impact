function E = ev_parameters()
%EV_PARAMETERS  Single source of truth for the Monte Carlo model parameters.
%   Every entry is documented in assumptions.csv (written by write_assumptions.m)
%   with either a cited source or the label ASSUMPTION.

%% Simulation set-up
E.seed     = 20261120;          % master random seed
E.nMC      = 4000;              % Monte Carlo days per case (R2: 1000 -> 4000, ageing convergence)
E.dt_h     = 0.25;              % 15-min resolution
E.T        = 96;                % steps per simulated day
E.t0_h     = 12;                % window 12:00 (day d) -> 12:00 (day d+1)
E.pens     = [0 0.10 0.25 0.50 0.75 1.00];
E.strats   = {'S1','S2','S3','S4'};
E.stratNames = {'S1 uncontrolled','S2 timer-delayed','S3 TOU-aware','S4 valley-filling (LP)'};
E.techs    = {'LA','MIX','LI'};
E.techNames = {'All lead-acid','Mixed (50 % Li-ion)','All Li-ion'};
E.liShare  = [0 0.5 1.0];
E.Vsub     = 1.00;              % pu, substation voltage (as in Baran & Wu)
E.Vlimit   = 0.95;              % pu, lower statutory limit used for violation metric

%% Fleet size (definition of 100 % penetration)
E.nE3W_BD      = 6.0e6;         % E3Ws in Bangladesh (Moazzem & Mahmud, CPD 2025)
E.nHH_BD       = 41.01e6;       % households, Population & Housing Census 2022 (BBS)
E.rho100       = E.nE3W_BD / E.nHH_BD;   % vehicles per household = 100 % penetration
E.PhhPeak_kW   = 1.0;           % ASSUMPTION diversified peak demand per urban household

%% Vehicle and battery
E.share60V     = 0.5;           % ASSUMPTION share of 60 V packs (48 V otherwise), CPD 2025 Table 7
E.Ah_LA        = [100 120];     % lead-acid capacity range (Ah), CPD 2025 Table 7 (58-120 Ah)
E.DoD          = [0.80 0.10 0.50 0.95];  % ASSUMPTION trunc. normal [mean sd lo hi] daily DoD
E.etaCh_LA     = 0.885;         % Simulink charger-A model (overwritten by run_pq_study result)
E.etaBat_LA    = 0.70;          % ASSUMPTION lead-acid charge (Wh) efficiency incl. overcharge, cf. Divya & Ostergaard 2009
E.etaCh_LI     = 0.918;         % Simulink charger-B model (overwritten by run_pq_study result)
E.etaBat_LI    = 0.95;          % ASSUMPTION Li-ion charge (Wh) efficiency
E.Pdc_LA       = [0.70 1.00];   % kW into battery, ASSUMPTION consistent with CPD 2025 (10-12 h, 10-12 kWh)
E.Pdc_LI       = [0.90 1.30];   % kW into battery, ASSUMPTION
% displacement power factor used in the fundamental-frequency load flow;
% overwritten by run_pq_study results when available (Simulink charger A/B)
E.DPF_LA       = 0.870;
E.DPF_LI       = 0.998;

%% Plug-in / plug-out behaviour (hours, may exceed 24 = next day)
E.arr          = [22.0 1.25 19.0 26.0];  % ASSUMPTION trunc. normal; CPD 2025: charging mostly after 9 PM
E.dep          = [31.5 1.00 29.0 34.0];  % ASSUMPTION 07:30 next morning, 05:00-10:00

%% Strategies
E.S2delay_h    = 2.0;           % ASSUMPTION timer delay after plug-in
E.touPeak      = [17 23];       % BERC peak period 17:00-23:00 (off-peak 23:00-17:00)
E.S4.nSeg      = 12;            % tangent segments for piecewise-linear quadratic objective
E.S4.Mshort    = 1e3;           % penalty on unserved energy (per kWh)

%% Distribution transformers (IEEE C57.91-2011 Clause 7)
E.kTR          = 1.00;          % ASSUMPTION rating = pre-E3W annual-peak kVA of the load point
E.tr.dTO_R     = 55;            % K, top-oil rise at rated load (65 C-rise ONAN) ASSUMPTION typical
E.tr.dH_R      = 25;            % K, hot-spot over top-oil at rated load      ASSUMPTION typical
E.tr.R         = 5.0;           % ratio load loss / no-load loss              ASSUMPTION
E.tr.n         = 0.8;           % ONAN exponent (IEEE C57.91 Table)
E.tr.m         = 0.8;           % ONAN exponent (IEEE C57.91 Table)
E.tr.tauTO_h   = 3.0;           % h, top-oil time constant                    ASSUMPTION
E.tr.tauW_h    = 4/60;          % h, winding time constant                    ASSUMPTION
E.tr.life_h    = 180000;        % h, normal insulation life (IEEE C57.91)
E.tr.PEC_R     = 0.10;          % pu winding eddy loss at rated (C57.110)     ASSUMPTION
E.tr.POSL_R    = 0.05;          % pu other stray loss at rated (C57.110)      ASSUMPTION

%% Revision R1: base-load de-embedding, energy calibration, hosting capacity
E.Efield_kWh   = [10 12];       % kWh/vehicle/day grid energy reported for Rangpur (CPD2025)
E.deembedFrac  = [0.5 1.0];     % ASSUMPTION share of today's fleet already grid-charged in 2023 data
E.deembedSweep = [0.25 0.75];   % additional shares f for the de-embedding sweep (R2; with 0, 0.5, 1)
E.baseShape    = 'orig';        % 'orig' | 'res' | 'deNN' (de-embedded shapes, deembed_base.m)
% energy-calibrated lead-acid case: easy-bike pack 60 V / 120 Ah (CPD2025, easy-bike
% specification) and a daily DoD chosen so that the mean grid energy falls in the
% 10-12 kWh/day reported by CPD2025 (ASSUMPTION, calibration)
E.cal.share60V = 1.0;
E.cal.Ah_LA    = [120 120];
E.cal.DoD      = [0.95 0.03 0.88 1.00];
E.cal.depShiftLong = 1.5;       % h, ASSUMPTION later plug-out so the window covers 10-12 h of charging
% hosting capacity (feeder): additional fleet density up to 5 x the national average
E.host.pens    = [0 0.5 1 1.5 2 2.5 3 4 5];
E.host.nMC     = 500;           % Monte Carlo days for the 0-500 % runs (runtime)
E.host.techs   = [1 3];         % all lead-acid (charger A), all Li-ion (charger B)
E.host.dVlim   = 0.03;          % pu, ASSUMPTION max. E3W-induced voltage drop (planning margin)
E.host.FEQAlim = 1.0;           % IEEE C57.91 normal ageing (8760 h/yr) of any transformer
% ageing as a function of transformer rating ratio (x pre-E3W peak kVA)
E.krGrid       = 0.6:0.05:1.4;
% garage hotspot: one concentrated garage on one distribution transformer
E.gar.Skva     = [200 250 400]; % ASSUMPTION typical 11/0.4 kV pole/plinth transformer sizes
E.gar.preload  = [0.8 1.0 1.1]; % ASSUMPTION annual-peak base loading / rating before the garage
E.gar.pfBase   = 0.90;          % ASSUMPTION (as PQ model)
E.gar.N        = [0 25 50 75 100 125 150 200 250 300];
E.gar.techs    = [1 3];

%% Revision R1, step P1: realism and methodological extensions
E.VsubList     = [1.00 1.03 1.05];  % pu, substation-voltage sensitivity (P1.1)
E.lv.len_km    = 0.25;          % ASSUMPTION length of the LV service line to the garage
E.lv.r_ohm_km  = 0.32;          % ASSUMPTION resistance of a 95 mm2 Al LV conductor
E.lv.x_ohm_km  = 0.08;          % ASSUMPTION reactance
E.lv.V_kV      = 0.415;         % LV line-to-line voltage
E.res.sInd     = 0.30;          % ASSUMPTION flat industrial share removed for a residential shape (P1.3)
E.S2b.margin_h = 0.5;           % ASSUMPTION safety margin before the usual plug-out (S2b)
E.depErr_h     = 0.5;           % ASSUMPTION sd of the plug-out forecast error (S2b, S4-FE)
E.S4FE.energyErr = 0.15;        % ASSUMPTION sd of the relative energy forecast error (S4-FE)
E.S4FE.baseErr   = 0.05;        % ASSUMPTION sd of the relative base-load forecast error (S4-FE)
E.S4FE.margin_h  = 0.5;         % ASSUMPTION planning margin before the forecast plug-out (S4-FE)
E.S5.nSeg      = 12;            % tangents per quadratic (S5)
E.S5.xMax      = 2.0;           % pu, upper tangent point of transformer loading (S5)
E.S5.wFeeder   = 1.0;           % ASSUMPTION weight of the feeder term relative to one transformer
E.S5.Mshort    = 1e5;           % penalty on unserved energy (per kWh, S5 objective in pu^2)
E.taper.socPts = [0 0.8 1.0];   % ASSUMPTION state-of-charge points of the charging EMF curve
E.taper.ePts   = [2.05 2.25 2.40];  % ASSUMPTION cell EMF (V) at those points
E.sobol.N      = 256;           % Saltelli base sample size (P1.6)
E.sobol.nDays  = 30;            % Monte Carlo days per Sobol evaluation (common random numbers)
E.sobol.par    = {'Plug-in time shift (h)', -1, 1; 'Plug-out time shift (h)', -1, 1; ...
                  'Mean daily DoD (-)', 0.65, 0.95; 'Charger power scale (-)', 0.7, 1.3; ...
                  'Lead-acid charge efficiency', 0.60, 0.80; 'Household demand (kW)', 0.8, 1.2; ...
                  'Transformer rating ratio', 0.8, 1.25; 'Ambient offset (K)', -2, 2; ...
                  'Li-ion share (-)', 0, 1; 'Substation voltage (pu)', 1.00, 1.05};

%% Sensitivity analysis (Phase 6)
E.sens.nMC     = 1000;
E.sens.Pscale  = [0.7 1.3];
E.sens.arrShift = [-1 1];
E.sens.kTR     = [0.8 1.25];
E.sens.liShare = [0 1];
E.sens.tempMonths = {1, 5};   % ambient of coolest (Jan) vs hottest (May) month
E.sens.PhhPeak = [0.8 1.2];  % kW per household (changes fleet size inversely)
end
