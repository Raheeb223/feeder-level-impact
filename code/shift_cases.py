"""Behaviour-shift scenarios: the vehicles of these garages behave differently from the distributions on
which the forecasts were trained (params_v2). Each scenario overrides parameters. All values are assumptions,
fixed before the runs and chosen to be clearly outside the training distribution. 'regime' and 'restday' are
structural changes that the training generator cannot produce."""
SHIFTS = {
    "early": {"dep_pop": (30.0, 1.0, 27.5, 33.0)},                          # plug-out 1.5 h earlier
    "irregular": {"dep_pop": (31.5, 1.44, 28.0, 34.5), "dep_sd_within": 1.2,  # doubled day-to-day sd
                  "arr_pop": (22.0, 1.80, 18.0, 26.0), "arr_sd_within": 1.5,
                  "DoD_pop": (0.80, 0.161, 0.40, 0.95), "DoD_sd_within": 0.15, "DoD_rho": 0.0},
    "aged": {"SOH_LA": (0.40, 0.60)},                                       # below the training range 0.6-1.0
    "roadtest": {"SOH_LA": (0.10, 0.30)},                                   # usable 10-36 Ah: contains the measured 12.5 Ah and the 30 Ah rating of the tested pack
    "socnoise": {"socEst_sd_LA": 0.20, "socEst_sd_LI": 0.10},               # doubled SOC-estimate error
    "light": {"DoD_pop": (0.50, 0.12, 0.20, 0.85)},                         # shallow daily use
    "regime": {"regime": (182, 0.5, -1.5)},                                 # mid-year change of working hours
    "restday": {"rest_dow": (4, 0.15)},                                     # weekly rest day on Friday
    # revision 3: behaviour the generator does not contain
    "latedeep": {"arr_dod_rho": 0.6},                                       # later plug-in -> deeper discharge
    "socbias": {"socEst_bias_LA": 0.10},                                    # rest-voltage SOC estimate biased high by 0.10
}
