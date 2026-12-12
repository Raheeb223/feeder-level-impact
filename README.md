# Feeder-level impact of easy-bike (E3W) charging in Bangladesh

Simulation framework for studying how battery-rickshaw ("easy-bike", electric three-wheeler, E3W)
charging affects a Bangladesh 11 kV distribution feeder. The main case is a 10-vehicle charging garage
on a GIS-parameterised DPDC feeder. The framework covers voltage, losses, phase imbalance and neutral
current, distribution-transformer ageing (IEEE C57.91 / C57.110) and harmonics (IEEE 519-2022,
IEC 61000-3-2). It also includes physics-informed machine learning for forecasting and charging control.

This repository accompanies the article *Grid impact and charging coordination of electric three-wheeler
garages on a GIS-parameterised 11 kV feeder in Bangladesh* (manuscript in preparation). Every number,
table and figure of the article is regenerated from the scripts below.

> **Status:** the v2 pipeline (DPDC feeder, 10-vehicle garage, Simscape chargers, machine learning,
> one-year evaluation of the charging strategies) is complete and reproducible. The v1 benchmark
> pipeline (IEEE 33/69-bus feeders, national fleet) is kept for reference. See [Status](#status).

## Research question

What does an E3W garage do to a Bangladeshi 11 kV distribution feeder, and how far can transformer-aware
charging coordination, assisted by physics-informed forecasts of each vehicle's need, reduce voltage
deviation, losses, transformer ageing and harmonics without compromising the charging requirement?

## Framework

```
DPDC GIS + DPDC reports + OSM ──► feeder reconstruction ──► OpenDSS model (11 kV + 4-wire LV)
PGCB 2023 demand, Dhaka temperature ─────────────────────────────┘          │
10-vehicle garage model (48/60 V, lead-acid / Li-ion, taper, SOH) ──► ML forecasts ──► charging optimisation
Simscape Electrical charger models (diode-bridge, PFC) ──► harmonic spectra ─┐                    │
                                                    power flow ◄────────────┴────────────────────┘
                                                        │
                       IEEE C57.91 / C57.110 thermal ageing, IEEE 519 / IEC 61000-3-2 assessment
```

## What is real, what is modelled

| Quantity | Origin |
|---|---|
| Distribution-transformer ratings, %Z, losses, vector group, location, feeder membership | DPDC public GIS (published) |
| Feeder annual import and sales energy, substation transformer ratings, system power factor | DPDC Executive Summary, Oct 2023 (published) |
| Substation location | OpenStreetMap |
| Feeder connectivity | **Reconstructed**: minimum spanning tree over the GIS pole coordinates (the public data carry no line connectivity) |
| Conductor type, pole-top geometry, earthing, LV route length | **Assumed** (conductor data from manufacturer datasheets), varied in the sensitivity analysis |
| Vehicle behaviour, battery state of health | **Assumed** distributions from published field reports; simulated |
| Charger harmonic spectra | **Simulated** (Simscape Electrical); model predictions, not measurements |
| Road test | **Measured**: battery current of a 48 V, 30 Ah battery rickshaw, Aftabnagar, Dhaka, full charge to cut-off, 1 s interval |

The feeder is described as *GIS-parameterised*, not as an exact replica of the DPDC network. All
machine-learning results are based on simulated training data and are not experimentally validated.

## Repository structure

```
run_all.m                     v1 benchmark pipeline (MATLAB)
code/
  download_dpdc.py            DPDC public GIS layers  -> data/raw_dpdc/
  download_osm.py             OpenStreetMap substations -> data/raw_osm/
  feeder_reconstruct.py       feeder selection and topology reconstruction -> data/feeder/
  params_v2.py                every v2 parameter with value, unit, status (GIS/Published/Assumption) and source
  feeder_dss.py               OpenDSS model (3-wire 11 kV, Dyn11 DTs, explicit 4-wire LV with neutral)
  feeder_calibrate.py         load calibration to the published feeder energy, base case
  garage_pcc.py               short-circuit data at the garage (input to the Simscape model)
  garage_model.py             10-vehicle garage: vehicles, behaviour, battery physics, LP/MPC scheduler
  harmonics_v2.py             harmonic superposition of Simscape spectra, IEEE 519 statistics
  thermal.py                  IEEE C57.91 / C57.110 hot-spot and ageing (Python port, verified)
  evaluate_v2.py              one-year evaluation of a strategy (power flow, PQ, thermal)
  run_v2.py                   all cases in parallel -> results/v2/runs/
  ml_forecast.py              Task A: energy and plug-out forecasts (baselines, ML, PI-XGBoost, quantiles)
  ml_surrogate.py             Task B: surrogate of the evaluation chain
  field_test_v2.py            evaluation of the road test and comparison with the vehicle model
  generalise_v2.py            inputs of the feeder ensemble and of the other feeders
  shift_cases.py, ml_shift.py behaviour shifts and domain-randomised forecasts
  generalise_analysis.py      replication, shift, ensemble and feeder statistics (bootstrap, Wilcoxon)
  verify_chargerA.py          independent solution of charger A, compared with Simscape
  simulink/verify_simscape.m  checks of the Simscape models (connections, time step, network, short circuit)
  superpos_r3.py              superposition against the full Simscape garage (simulink/run_superpos_r3.m)
  verify_thermal_analytic.py  thermal model against closed-form IEEE C57.91 / C57.110 results
  ml_baselines.py, ml_ablation.py, ml_online.py, ml_r3.py   forecast baselines, ablation, online forecasts
  charger_diversity.py        phase-angle diversity between diode-bridge chargers
  multi_garage_lv.py          many garages with explicit LV connections
  tune_ratio_r3.py            tuning of the ratio planner on validation garages
  analyse_r2.py, analyse_r3.py   statistics of the extended runs (replicates, trade-off fronts, shifts)
  rerun_all_r3.sh             full regeneration of all results in the correct order
  macros_v2.py, figures_v2.py numbers, tables and figures of the paper, generated from the result files
  simulink/                   Simscape Electrical charger-cluster models (builder scripts and .slx files)
  *.m                         v1 Monte Carlo, strategies, thermal and harmonic models, IEEE 33/69 benchmarks
data/
  dpdc_gis_snapshot_2026-11-29.zip   DPDC GIS layers as downloaded on 29 November 2026, with download log
  feeder/, feeders/           reconstructed feeders (buses, lines, transformers, selection table)
  raw_osm/                    OpenStreetMap substation extract
  base_profile_2023.csv       PGCB hourly national demand 2023 (365 x 24, MW)
  dhaka_temp.csv              hourly ambient temperature, Dhaka 2023 (NASA POWER)
  field_test_normal.csv       single-vehicle road test (measured current)
```

## Requirements

* MATLAB R2023a or newer with Simulink, Simscape, Simscape Electrical, Optimization Toolbox,
  Statistics and Machine Learning Toolbox (Parallel Computing Toolbox optional)
* Python 3.10 with the packages in `requirements.txt` (OpenDSS via `opendssdirect.py`)

```
python -m pip install -r requirements.txt
```

## Reproducing

The complete regeneration, in the correct order, is

```
bash code/rerun_all_r3.sh               # several days on 10 cores; log: results/v2/rerun_all.log
```

The individual steps are:

```
python code/download_dpdc.py .          # public DPDC GIS layers (about 170 MB), or unzip data/dpdc_gis_snapshot_2026-11-29.zip into data/
python code/download_osm.py .
python code/feeder_reconstruct.py .
python code/feeder_calibrate.py
python code/garage_pcc.py
matlab -batch "cd code/simulink; run_pq_v2"   # Simscape garage, single-charger and sweep models
python code/verify_chargerA.py          # independent check of charger A
python code/verify_thermal_analytic.py  # C57.91/C57.110 model against closed-form results
matlab -batch "cd code/simulink; verify_simscape"
python code/generalise_v2.py            # feeder ensemble and other feeders
python code/ml_forecast.py              # Task A
python code/ml_shift.py                 # forecasts under behaviour shift, domain-randomised models
python code/run_v2.py                   # all one-year cases (parallel; several hours on 10 cores)
python code/ml_surrogate.py             # Task B
python code/ml_splits.py                # Task A errors on the training, validation and test garages
python code/macros_v2.py                # numbers and tables
python code/figures_v2.py feeder framework garage ml spectra profiles strategies pq thermal pareto sens convergence general
```

`field_test_v2.py` reads the charger efficiency from `paper/numbers_v2.tex`, so run it after `macros_v2.py`.

The spread between equally good LP schedules is computed from a second set of runs with another sufficient
penalty: set the environment variable `LP_M=1e3`, run `code/run_v2.py`, rename `results/v2/runs` to
`results/v2/runs_M1e3_old`, then run again with the default. Without it, this check is skipped. The penalty
1e3 is too small for valley filling with a preloaded transformer, so it is used for this check only.

The Simulink models are in `code/simulink/models_v2/` and open directly in MATLAB R2023a or newer.

## Data sources

* DPDC GIS layers, shared publicly on ArcGIS Online:
  * [Distribution transformers](https://services9.arcgis.com/JrBT6JVVu83wFjjB/arcgis/rest/services/DistributionTransformer_Alif_gdb/FeatureServer/0)
  * [Feeder-wise poles](https://services9.arcgis.com/JrBT6JVVu83wFjjB/arcgis/rest/services/FeederWisePole_Local_Table/FeatureServer/0)
  * [Feeder-wise cable length](https://services9.arcgis.com/JrBT6JVVu83wFjjB/arcgis/rest/services/DPDC_FeederWiseCableLength_AGOL/FeatureServer/0)
* DPDC monthly Executive Summary, October 2023: [dpdc.org.bd/list/exesummary](https://dpdc.org.bd/list/exesummary/Executive_summary_October%202023.pdf)
* OpenStreetMap substations through the [Overpass API](https://overpass-api.de/), © OpenStreetMap contributors, ODbL 1.0
* PGCB hourly generation and demand (2023 used): [UCI Machine Learning Repository, dataset 1175](https://archive.ics.uci.edu/dataset/1175/pgcb+hourly+generation+dataset+(bangladesh))
* NASA POWER hourly 2 m temperature, Dhaka, 2023: [power.larc.nasa.gov](https://power.larc.nasa.gov/api/temporal/hourly/point?parameters=T2M&community=RE&longitude=90.4125&latitude=23.8103&start=20230101&end=20231231&format=CSV&time-standard=LST)
* Conductor data: APAR Industries catalogues ([ACSR, BS 215-2](https://apar.com/wp-content/uploads/2021/02/1.-ACSR.pdf), [AAC, BS 215-1](https://apar.com/wp-content/uploads/2021/02/6.-AAC.pdf))

Third-party data remain the property of their providers. Because the public GIS layers can change, the
snapshot used in the article is stored in `data/dpdc_gis_snapshot_2026-11-29.zip`; the scripts can also
download the current layers.

## Status

| Module | State |
|---|---|
| v1 benchmark (IEEE 33/69-bus, national fleet, Simscape PQ, C57.91/C57.110, Monte Carlo, Sobol) | complete |
| DPDC feeder download, selection, reconstruction, OpenDSS model, energy calibration | complete |
| 10-vehicle garage model, Simscape garage circuit on the DPDC transformer | complete |
| ML forecasting, ML-assisted charging optimisation (simulated data only) | complete |
| Full-year runs, replicates, behaviour shifts, feeder ensemble, other feeders, surrogate | complete; results are regenerated by the scripts, not stored here |
| Superposition check, thermal verification, forecast baselines, many-garage LV, planner tuning | complete |

## Citation

If you use this code, please cite it with the metadata in [`CITATION.cff`](CITATION.cff)
(GitHub: *Cite this repository*).

## Author

Raheeb Sadman, Department of Electrical and Electronic Engineering, BRAC University, Dhaka, Bangladesh.

## Licence

Code: MIT (see `LICENSE`). Data: see "Data sources".
