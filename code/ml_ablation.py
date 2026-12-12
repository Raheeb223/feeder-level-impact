"""Ablation of the physics-informed parts of PI-XGBoost (revision 2, comment 2).

Four point models with the same XGBoost hyperparameters (depth 5, 600 trees, early stopping on the validation
garages) and the same physical upper bound E_max (applied to every model, as in the paper):
  plain       E_need learned directly
  mono        E_need learned directly, monotone non-decreasing in the 7-night energy ratio
  struct      E_need = E_phys x kappa, kappa learned without the monotone constraint
  PI          E_need = E_phys x kappa, kappa monotone in the 7-night energy ratio (the paper's PI-XGBoost)
Evaluated on the nominal test garages (all, 5 % deepest discharges, SOH < 0.7) and on the behaviour-shift
garages 401-404 of every scenario in shift_cases.py (models trained on the nominal generator).
Writes results/v2/ml/taskA_ablation.csv. All data are simulated."""
import csv, os
import numpy as np
import xgboost as xgb
import ml_forecast as MF
from ml_shift import dataset
from shift_cases import SHIFTS

VARIANTS = (("plain", False, False), ("mono", False, True), ("struct", True, False), ("PI", True, True))


def fit_all(tr, va):
    X, y, _, m = tr; Xv, yv, _, mv = va
    iE = MF.FEAT.index("E_phys")
    mono = tuple(1 if f == "ratio_mean7" else 0 for f in MF.FEAT)
    kw = dict(n_estimators=600, max_depth=5, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8, random_state=1,
              n_jobs=8, early_stopping_rounds=50)
    out = {}
    for name, struct, mon in VARIANTS:
        md = xgb.XGBRegressor(**(dict(kw, monotone_constraints=mono) if mon else kw))
        if struct:
            md.fit(X, y / np.maximum(m["Ephys"], 0.05), eval_set=[(Xv, yv / np.maximum(mv["Ephys"], 0.05))], verbose=False)
            out[name] = (lambda Z, md=md: Z[:, iE] * md.predict(Z))
        else:
            md.fit(X, y, eval_set=[(Xv, yv)], verbose=False)
            out[name] = md.predict
    return out


if __name__ == "__main__":
    nominal = lambda g: {}
    tr = dataset(MF.G_TRAIN, nominal); va = dataset(MF.G_VAL, nominal)
    M = fit_all(tr, va); print("fitted", flush=True)
    rows = []
    X, y, _, m = dataset(MF.G_TEST, nominal)
    deep = y >= np.percentile(y, 95); low = m["SOH"] < 0.7
    for k, f in M.items():
        p = np.clip(f(X), 0, m["Emax"]); praw = f(X)
        rows.append(dict(scenario="test", model=k, MAE=float(np.abs(p - y).mean()),
                         MAE_deep=float(np.abs(p - y)[deep].mean()), MAE_lowSOH=float(np.abs(p - y)[low].mean()),
                         share_above_Emax=float((praw > m["Emax"]).mean()), share_neg=float((praw < 0).mean())))
    for sc, pv in {"none": {}, **SHIFTS}.items():
        X, y, _, m = dataset(range(401, 405), lambda g: pv)
        for k, f in M.items():
            p = np.clip(f(X), 0, m["Emax"]); praw = f(X)
            rows.append(dict(scenario=sc, model=k, MAE=float(np.abs(p - y).mean()), MAE_deep="", MAE_lowSOH="",
                             share_above_Emax=float((praw > m["Emax"]).mean()), share_neg=float((praw < 0).mean())))
        print(sc, {r["model"]: round(r["MAE"], 3) for r in rows if r["scenario"] == sc}, flush=True)
    with open(os.path.join(MF.OUT, "taskA_ablation.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
