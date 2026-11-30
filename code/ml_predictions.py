"""Task A: test-split predictions of the fitted models (results/v2/ml/taskA_models.pkl) for the figures.
Writes results/v2/ml/taskA_test_predictions.csv (true energy, nameplate physics, XGBoost, PI-XGBoost,
the q=0.9 energy quantile, true and forecast plug-out, SOH, chemistry)."""
import csv
import os
import pickle

import numpy as np

import ml_forecast as MF

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "v2", "ml")

if __name__ == "__main__":
    mods = pickle.load(open(os.path.join(OUT, "taskA_models.pkl"), "rb"))
    rows = []
    for g in MF.G_TEST:
        rows += MF.vehicle_nights(g)
    X, yE, yD, m = MF.to_xy(rows)
    F = mods["FEAT"]
    Ephys = X[:, F.index("E_phys")]
    p_xgb = np.clip(mods["xgb"].predict(X), 0, m["Emax"])
    p_pi = np.clip(Ephys * mods["pi"].predict(X), 0, m["Emax"])
    q90 = np.clip(Ephys * mods["qmods"][("E", 0.9)].predict(X), 0, m["Emax"])
    d_xgb = mods["xd"].predict(X)
    d_q10 = mods["qmods"][("D", 0.1)].predict(X)
    is_li = X[:, F.index("is_li")]
    with open(os.path.join(OUT, "taskA_test_predictions.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["E_true", "E_phys", "E_xgb", "E_pi", "E_q90", "dep_true", "dep_xgb", "dep_q10", "SOH", "is_li"])
        for i in range(len(yE)):
            w.writerow(["%.4f" % yE[i], "%.4f" % Ephys[i], "%.4f" % p_xgb[i], "%.4f" % p_pi[i], "%.4f" % q90[i],
                        "%.3f" % yD[i], "%.3f" % d_xgb[i], "%.3f" % d_q10[i], "%.3f" % m["SOH"][i], int(is_li[i])])
    print(len(yE), "test vehicle-nights")
