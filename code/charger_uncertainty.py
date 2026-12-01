"""Uncertainty of the diode-bridge charger (A): 300 charger designs drawn by Latin hypercube, solved with the independent
Python circuit of verify_chargerA.py (agrees with Simscape within 0.5 %).

The ranges are assumptions around the base design (fixed before the run): transformer leakage reactance 1-8 % and
resistance 1-5 % per winding, DC inductor 0-5 mH, battery resistance 0.02-0.15 ohm, diode drop 0.6-1.1 V, diode on-resistance
0.005-0.05 ohm, rated EMF power 700-1000 W, pack 48 or 60 V, cell EMF 2.00-2.40 V, design voltage (tap) 220-240 V.
Output: results/v2/charger_uncertainty.csv"""
import csv, os
import numpy as np
from multiprocessing import Pool
from scipy.stats import qmc
import verify_chargerA as C

ROOT = C.ROOT
N = 300


def one(a):
    k, x = a
    C.Xpu, C.Rpu = x[0], x[1]
    C.Ldc, C.Rint, C.Vf, C.Ron = x[2], x[3], x[4], x[5]
    V = 60 if x[7] > 0.5 else 48
    # same design rule as charger A: secondary voltage for the rated EMF power at 2.15 V/cell, then scaled by the tap
    P = x[6]; d0 = C.design
    C.design = lambda E, _P: d0(E, P) * (230.0 / x[9])
    try:
        m = C.run(V, x[8])
    finally:
        C.design = d0
    return dict(i=k, Xpu=x[0], Rpu=x[1], Ldc_mH=1e3 * x[2], Rint=x[3], Vf=x[4], Ron=x[5], Prated=P, V=V, e=x[8], tap=x[9], **m)


if __name__ == "__main__":
    lo = [0.01, 0.01, 0.0001, 0.02, 0.6, 0.005, 700, 0, 2.00, 220]; hi = [0.08, 0.05, 0.005, 0.15, 1.1, 0.05, 1000, 1, 2.40, 240]
    X = qmc.scale(qmc.LatinHypercube(10, seed=2).random(N), lo, hi)
    with Pool(3) as p:
        R = p.map(one, list(enumerate(X)), chunksize=5)
    with open(os.path.join(ROOT, "results", "v2", "charger_uncertainty.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(R[0])); w.writeheader(); w.writerows(R)
    t = np.array([r["THD"] for r in R]); pg = np.array([r["Pgrid"] for r in R])
    print(np.percentile(t, [0, 5, 25, 50, 75, 95, 100]).round(1), np.percentile(pg, [0, 5, 50, 95, 100]).round(0), len(t))
