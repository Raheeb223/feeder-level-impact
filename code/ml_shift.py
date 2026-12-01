"""Generalisation test of the Task A forecasts to behaviour outside the training distribution.

Models trained on the nominal synthetic garages (1-40) are tested on garages 401-404 under every scenario of
shift_cases.py. A second set ('DR', domain randomisation) is trained on garages 1-40 whose behaviour
parameters are drawn at random from wide ranges. The DR ranges cover the parameter-shift scenarios, not the
two structural ones (regime, restday). Validation garages (41-50) are drawn like the training garages.
Writes results/v2/ml/taskA_shift.csv. All data are simulated."""
import csv, os
import numpy as np
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LinearRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import xgboost as xgb
import params_v2 as PV
import ml_forecast as MF
from shift_cases import SHIFTS

BASE = {k: p.value for k, p in PV.PAR.items()}


def setpar(pv):
    for k in [k for k in PV.PAR if k not in BASE]:
        del PV.PAR[k]
    for k, val in BASE.items():
        PV.PAR[k].value = val
    for k, val in pv.items():
        if k in PV.PAR:
            PV.PAR[k].value = val
        else:
            PV.add(k, val, "-", "Assumption")


def random_pv(g):
    rs = np.random.default_rng([77, g])
    aw = rs.uniform(0.5, 1.5); dw = rs.uniform(0.4, 1.2); mw = rs.uniform(0.05, 0.15)
    lo = rs.uniform(0.4, 0.7)
    s = rs.uniform(0.05, 0.20)
    mu_d = rs.uniform(29.5, 32.0); mu_m = rs.uniform(0.45, 0.85)
    return dict(arr_pop=(rs.uniform(21, 23), float(np.hypot(aw, 1.0)), 18.0, 26.0), arr_sd_within=aw,
                dep_pop=(mu_d, float(np.hypot(dw, 0.8)), mu_d - 3.0, mu_d + 3.0), dep_sd_within=dw,
                DoD_pop=(mu_m, float(np.hypot(mw, 0.08)), 0.20, 0.95), DoD_sd_within=mw, DoD_rho=rs.uniform(0, 0.6),
                SOH_LA=(lo, min(1.0, lo + rs.uniform(0.2, 0.4))), socEst_sd_LA=s, socEst_sd_LI=s / 2)


def dataset(gs, pvf):
    rows = []
    for g in gs:
        setpar(pvf(g)); rows += MF.vehicle_nights(g)
    setpar({})
    return MF.to_xy(rows)


def fit(tr, va):
    X, y, yD, m = tr; Xv, yv, yDv, mv = va
    iE = MF.FEAT.index("E_phys")
    lr = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), LinearRegression()).fit(X, y)
    mono = tuple(1 if f == "ratio_mean7" else 0 for f in MF.FEAT)
    kw = dict(n_estimators=600, max_depth=5, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8, random_state=1,
              n_jobs=2, early_stopping_rounds=50)
    pi = xgb.XGBRegressor(monotone_constraints=mono, **kw)
    pi.fit(X, y / np.maximum(m["Ephys"], 0.05), eval_set=[(Xv, yv / np.maximum(mv["Ephys"], 0.05))], verbose=False)
    xg = xgb.XGBRegressor(**dict(kw, max_depth=6)); xg.fit(X, y, eval_set=[(Xv, yv)], verbose=False)
    qE = MF.fit_quantile(X, y, Xv, yv, 0.9, m["Ephys"], mv["Ephys"])
    qD = MF.fit_quantile(X, yD, Xv, yDv, 0.1)
    return {"Linear regression": lr.predict, "XGBoost": xg.predict, "PI-XGBoost": lambda Z: Z[:, iE] * pi.predict(Z)}, \
        (lambda Z: Z[:, iE] * qE.predict(Z)), qD.predict, dict(qmods={("E", 0.9): qE, ("D", 0.1): qD})


if __name__ == "__main__":
    import pickle
    from scipy.stats import norm
    nominal = lambda g: {}
    models = {}
    for tag, pvf in (("nominal", nominal), ("DR", random_pv)):
        models[tag] = fit(dataset(MF.G_TRAIN, pvf), dataset(MF.G_VAL, pvf)); print("fitted", tag, flush=True)
    pickle.dump(models["DR"][3], open(os.path.join(MF.OUT, "taskA_models_DR.pkl"), "wb"))
    iE = MF.FEAT.index("E_phys"); iM = MF.FEAT.index("E_mean7"); iD = MF.FEAT.index("dep_mean7"); iS = MF.FEAT.index("dep_sd7")
    out = []
    for sc, pv in {"none": {}, **SHIFTS}.items():
        X, y, yD, m = dataset(range(401, 405), lambda g: pv)
        P = {("-", "Physics (nameplate)"): X[:, iE], ("-", "Mean-7"): X[:, iM]}
        for tag, (M, *_) in models.items():
            for k, f in M.items():
                P[(tag, k)] = f(X)
        for (tag, k), p in P.items():
            p = np.clip(p, 0, m["Emax"])
            out.append(dict(scenario=sc, training=tag, model=k, n=len(y), **MF.metrics(y, p), bias=float((p - y).mean()),
                            covE90="", covD10="", lateD=""))
        for tag, (_, qE, qD, _) in models.items():
            out.append(dict(scenario=sc, training=tag, model="quantiles", n=len(y), MAE="", RMSE="", R2="", MAPE="", bias="",
                            covE90=float((y <= np.clip(qE(X), 0, m["Emax"])).mean()), covD10=float((yD <= qD(X)).mean()),
                            lateD=float(np.maximum(qD(X) - yD, 0).mean())))
        z = norm.ppf(0.1)
        sd = X[:, iS] * np.sqrt(7 / 6)
        out.append(dict(scenario=sc, training="-", model="quantiles HIST", n=len(y), MAE="", RMSE="", R2="", MAPE="", bias="",
                        covE90="", covD10=float((yD <= X[:, iD] + z * sd).mean()), lateD=""))
        print(sc, {f"{t}/{k}": round(np.abs(np.clip(p, 0, m["Emax"]) - y).mean(), 3) for (t, k), p in P.items()}, flush=True)
    with open(os.path.join(MF.OUT, "taskA_shift.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
