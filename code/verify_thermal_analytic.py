"""Analytical checks of the IEEE C57.91 / C57.110 model in thermal.py (revision 3).
1 rated sinusoidal load at constant ambient: hot spot = ambient + top-oil rise + hot-spot rise (closed form)
2 hot spot of 110 degC: ageing acceleration factor = 1 (C57.91 Eq. 2)
3 load step: top-oil and hot-spot rises follow the closed-form exponentials of C57.91 Clause 7
4 C57.110 harmonic loss factors of a test spectrum against a hand calculation
Writes results/v2/thermal_analytic_check.json."""
import json, os
import numpy as np
from thermal import thermal, harmonic_loss_factor
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tr = dict(dTO_R=50, dH_R=15, R=2860 / 480, n=0.8, m=0.8, tauTO_h=3, tauW_h=4 / 60, PEC_R=0.10, POSL_R=0.05, ref_C=110)
dt = 0.25; T = 96
err = {}
# 1 steady state at rated load
thH, FEQA, thTO = thermal(np.ones((1, T)), np.ones((1, T)), np.full(T, 30.0), dt, tr)
err["rated_hotspot_K"] = float(np.abs(thH - (30 + 50 + 15)).max())
err["rated_FEQA_rel"] = float(abs(FEQA[0] / np.exp(15000 / 383 - 15000 / (95 + 273)) - 1))
# 2 FAA = 1 at the reference hot spot
thH, FEQA, _ = thermal(np.ones((1, T)), np.ones((1, T)), np.full(T, 45.0), dt, tr)
err["FAA_at_110_rel"] = float(abs(FEQA[0] - 1))
# 3 step from no load to rated load (single cycle, closed-form exponentials)
N = 4 * T; ell = np.ones((1, N)); ell[0, 0] = 0.0
thH, _, thTO = thermal(ell, ell, np.zeros(N), dt, tr, nCycles=1)
t = dt * np.arange(N)
U0 = 50 * (1 / (tr["R"] + 1)) ** 0.8
dTO = 50 + (U0 - 50) * np.exp(-t / tr["tauTO_h"]); dTO[0] = U0
dH = 15 * (1 - np.exp(-t / tr["tauW_h"])); dH[0] = 0.0
err["step_topoil_K"] = float(np.abs(thTO[0] - dTO).max()); err["step_hotspot_K"] = float(np.abs(thH[0] - dTO - dH).max())
# 4 harmonic loss factors (C57.110): FHL = sum(Ih^2 h^2)/sum(Ih^2), FHL-STR with exponent 0.8
r = np.zeros((50, 1)); r[0] = 1; r[2] = 0.35; r[4] = 0.08; r[6] = 0.04
FHL, FHLS = harmonic_loss_factor(r, np.arange(1, 51))
h = np.array([1, 3, 5, 7]); a = np.array([1, 0.35, 0.08, 0.04])
err["FHL_rel"] = float(abs(np.ravel(FHL)[0] / ((a ** 2 * h ** 2).sum() / (a ** 2).sum()) - 1))
err["FHLSTR_rel"] = float(abs(np.ravel(FHLS)[0] / ((a ** 2 * h ** 0.8).sum() / (a ** 2).sum()) - 1))
err["max_K"] = max(err[k] for k in err if k.endswith("_K")); err["max_rel"] = max(err[k] for k in err if k.endswith("_rel"))
json.dump(err, open(os.path.join(ROOT, "results", "v2", "thermal_analytic_check.json"), "w"), indent=1)
print(err)
