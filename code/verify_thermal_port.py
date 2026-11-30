"""Compare the Python C57.91/C57.110 port (thermal.py) with the MATLAB reference output
(results/v2/thermal_port_check.csv written by verify_thermal_port.m)."""
import csv, json, os
import numpy as np
from thermal import thermal, harmonic_loss_factor
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = list(csv.DictReader(open(os.path.join(ROOT, "results", "v2", "thermal_port_check.csv"))))
K = np.array([float(r["K"]) for r in R]); Ta = np.array([float(r["Tamb"]) for r in R])
r = np.zeros((50, 1)); r[0] = 1; r[2] = 0.35; r[4] = 0.08; r[6] = 0.04
FHL, FHLS = harmonic_loss_factor(r, np.arange(1, 51))
tr = dict(dTO_R=50, dH_R=15, R=2860 / 480, n=0.8, m=0.8, tauTO_h=3, tauW_h=4 / 60, PEC_R=0.10, POSL_R=0.05, ref_C=110)
K2 = K ** 2
ellTO = K2 * (1 + FHL * 0.10 + FHLS * 0.05) / 1.15; ellH = K2 * (1 + FHL * 0.10) / 1.10
thH, FEQA, thTO = thermal(ellTO[None], ellH[None], Ta, 0.25, tr)
res = dict(max_abs_thH_K=float(np.abs(thH[0] - np.array([float(x["thH"]) for x in R])).max()),
           max_abs_thTO_K=float(np.abs(thTO[0] - np.array([float(x["thTO"]) for x in R])).max()),
           rel_FEQA=float(abs(FEQA[0] / float(R[0]["FEQA"]) - 1)), FHL_py=float(FHL[0]), FHL_m=float(R[0]["FHL"]))
json.dump(res, open(os.path.join(ROOT, "results", "v2", "thermal_port_check.json"), "w"), indent=1)
print(res)
assert res["max_abs_thH_K"] < 1e-6 and res["rel_FEQA"] < 1e-9
