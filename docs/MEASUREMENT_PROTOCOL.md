# Field measurements that would validate the model

Battery discharge has been measured in a road test of an E3W (`data/field_test_normal.csv`). The measurements below
extend this to charging, the garage and the network. The templates in `data/measured/templates/` are empty; put your files in
`data/measured/` with the same names and run `python code/compare_measurements.py`.

The priority order below gives the most validation for the least effort. **A and B together are enough for a first
credible validation section.**

## A. One charger, one charging session (half a day)
Purpose: validates the charger circuit model (power, efficiency, power factor, spectrum, taper).

1. Choose a common diode-bridge (iron-core) charger and a 48 V or 60 V lead-acid pack. Photograph both nameplates.
2. AC side: single-phase power-quality analyser (class A or S, IEC 61000-4-30) at the charger plug.
   Record every minute: V, I, P, Q, PF, THDi and harmonic currents h = 1-25 (magnitude; phase angle if available).
3. DC side: clamp meter and voltmeter on the battery, every 5 min (`battery_V`, `battery_A`).
4. Start from a deeply discharged pack and log to the end of charge.
5. Save three oscilloscope captures of v(t) and i(t) (start, middle, end), at least 10 kHz, at least 10 cycles.
6. Repeat with a second charger, and with a PFC/Li-ion charger if one is available.

Templates: `charger_session.csv`, `charger_harmonics.csv`.

## B. One garage, 2-4 weeks (a logbook and an energy meter per charger)
Purpose: validates the behaviour distributions and tests the forecasts on real drivers.

For every vehicle and night: plug-in time, plug-out time, energy (kWh, plug-in energy meter with +-1-2 % accuracy),
whether the battery was full, charger type, pack voltage and nameplate Ah.
The forecasts use the seven previous nights, so at least 21 nights per vehicle are needed for a test.

Template: `garage_log.csv`. Use anonymous vehicle numbers; do not record names or registration numbers.

## C. Garage service point, one week
Purpose: validates TDD, neutral current, voltage drop and unbalance.

Three-phase analyser at the garage service, 10-min (and 15-min) values of V, I (three phases and neutral), P, Q, THD and
harmonics, weekly 95th/99th percentiles. Record the cable type, its length and the DT code on the pole.

## D. Distribution transformer and feeder (needs DPDC permission)
Purpose: validates DT loading and the 11 kV model.

DT: LV currents and voltages for a week, with top-oil temperature if possible.
Feeder: hourly current and voltage log of feeder 40312 at the Matuail substation for a few days, and the single-line
diagram or conductor list. Even the conductor type and the order of the DTs would remove the largest assumption.

## Safety and permission
Mains and battery measurements are to be made by, or under, a qualified person. Get written permission from the garage
owner (A-C) and from DPDC (C-D). Check your university's ethics rules for the logbook.

## What to report
Instrument model, class, calibration date, date and place, nameplates, sampling interval, missing data, and all sessions,
including those that disagree with the model.
