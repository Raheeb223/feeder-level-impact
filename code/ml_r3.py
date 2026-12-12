"""Revision 3: forecast-level analyses (no power flow).
  base    point accuracy and quantile coverage of every forecast on the ten test garages
  shift   the same on garages 401-416 of every behaviour-shift scenario (shift_cases.py)
  small   small-data regime: models trained on 1, 2, 5, 10 or 40 garages and their first 30, 90 or 365 nights
Writes results/v2/ml/r3_base.csv, r3_shift.csv, r3_small.csv. All data are simulated."""
import os, sys, pickle
import numpy as np
import pandas as pd
import xgboost as xgb
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LinearRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import params_v2 as PV
import ml_forecast as MF
import ml_baselines as MB
from ml_shift import setpar, random_pv, dataset
from shift_cases import SHIFTS

OUT = MF.OUT
SHG = range(401, 417)
KW = dict(n_estimators=600, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8, random_state=1, n_jobs=4,
          early_stopping_rounds=50)
iE = MF.FEAT.index("E_phys"); iR = MF.FEAT.index("ratio_mean7"); iM = MF.FEAT.index("E_mean7")
MONO = tuple(1 if f == "ratio_mean7" else 0 for f in MF.FEAT)


def fit_points(tr, va):
    X, y, _, m = tr; Xv, yv, _, mv = va
    lr = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), LinearRegression()).fit(X, y)
    xg = xgb.XGBRegressor(max_depth=6, **KW).fit(X, y, eval_set=[(Xv, yv)], verbose=False)
    pi = xgb.XGBRegressor(max_depth=5, monotone_constraints=MONO, **KW)
    pi.fit(X, y / np.maximum(m["Ephys"], 0.05), eval_set=[(Xv, yv / np.maximum(mv["Ephys"], 0.05))], verbose=False)
    rmed = float(np.median(np.log(np.maximum(y, 1e-3) / np.maximum(m["Ephys"] * X[:, iR], 1e-3))))
    return {"Linear regression": lr.predict, "XGBoost": xg.predict,
            "PI-XGBoost": lambda Z: Z[:, iE] * pi.predict(Z),
            "Running ratio": lambda Z: Z[:, iE] * Z[:, iR] * np.exp(rmed)}


def planner_forecasts(g):
    """Quantile forecasts of every planner for garage g (current PV settings): dict name -> (E_q, dep_q)."""
    F = {"ML": MF.forecasts_for(g=g), "ML-DR": MF.forecasts_for(g=g, models="taskA_models_DR.pkl"),
         "HIST": MF.hist_forecasts_for(g=g)}
    for k in ("RATIO", "EWMA", "LRP", "MLA"):
        F[k] = MB.forecasts(k, g=g)
    R = MB.forecasts("RATIO", g=g, qE=0.5, return_rows=True)
    pt = {"Running ratio": R["E_q"]}
    E = MB.forecasts("EWMA", g=g, qE=0.5); pt["Smoothed ratio"] = E["E_q"]
    rows = R["rows"]
    nv = max(r["k"] for r in rows) + 1; nd = 365
    Et = np.zeros((nv, nd)); Dt = np.zeros((nv, nd)); Ep = np.zeros((nv, nd)); M7 = np.zeros((nv, nd))
    for r in rows:
        Et[r["k"], r["d"]] = r["E_need"]; Dt[r["k"], r["d"]] = r["dep"]; Ep[r["k"], r["d"]] = r["E_phys"]
        M7[r["k"], r["d"]] = r["E_mean7"] if r["d"] >= MF.LAG else np.nan
    pt["Nameplate"] = Ep; pt["Mean-7"] = M7
    return F, pt, Et, Dt


def evaluate(gs, points, tag):
    rows = []; acc = {}
    for g in gs:
        F, pt, Et, Dt = planner_forecasts(g)
        sl = (slice(None), slice(MF.LAG, None))
        X, y, _, m = MF.to_xy(MF.vehicle_nights(g))
        for name, f in points.items():
            if name == "Running ratio":
                continue                      # the planner's own running ratio is evaluated below
            p = np.clip(f(X), 0, m["Emax"])
            acc.setdefault(("mae", name), []).append(np.abs(p - y))
        for name, P in pt.items():
            acc.setdefault(("mae", name), []).append(np.abs(P[sl] - Et[sl]).ravel())
        for name, (Fq) in F.items():
            acc.setdefault(("covE", name), []).append((Et[sl] <= Fq["E_q"][sl]).ravel())
            acc.setdefault(("covD", name), []).append((Dt[sl] <= Fq["dep_q"][sl]).ravel())
    for (kind, name), v in acc.items():
        rows.append(dict(scenario=tag, kind=kind, model=name, value=float(np.concatenate(v).mean())))
    return rows


def main_base():
    nominal = lambda g: {}
    pts = fit_points(dataset(MF.G_TRAIN, nominal), dataset(MF.G_VAL, nominal))
    rows = evaluate(MF.G_TEST, pts, "test")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "r3_base.csv"), index=False)
    print(pd.DataFrame(rows).pivot(index="model", columns="kind", values="value"))


def main_shift():
    nominal = lambda g: {}
    pts = fit_points(dataset(MF.G_TRAIN, nominal), dataset(MF.G_VAL, nominal))
    pdr = fit_points(dataset(MF.G_TRAIN, random_pv), dataset(MF.G_VAL, random_pv))
    pts["PI-XGBoost (DR)"] = pdr["PI-XGBoost"]
    rows = []
    for sc, pv in {"none": {}, **SHIFTS}.items():
        setpar(pv)
        rows += evaluate(SHG, pts, sc)
        setpar({})
        df = pd.DataFrame([r for r in rows if r["scenario"] == sc])
        print(sc, df.pivot(index="model", columns="kind", values="value").round(3).to_dict(), flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(OUT, "r3_shift.csv"), index=False)


def main_small():
    nominal = lambda g: {}
    tr_all = dataset(MF.G_TRAIN, nominal); va = dataset(MF.G_VAL, nominal); te = dataset(MF.G_TEST, nominal)
    X, y, _, m = tr_all; Xt, yt, _, mt = te
    deep = yt >= np.percentile(yt, 95); low = mt["SOH"] < 0.7
    rows = []
    for ng in (1, 2, 5, 10, 40):
        for nd in (30, 90, 365):
            for rep in range(3 if ng < 40 else 1):
                rs = np.random.default_rng([5, ng, rep])
                gs = rs.choice(np.array(list(MF.G_TRAIN)), ng, replace=False)
                sel = np.isin(m["g"], gs) & (m["d"] < nd)
                sub = (X[sel], y[sel], None, {k: v[sel] for k, v in m.items()})
                pts = fit_points(sub, va)
                for name, f in pts.items():
                    p = np.clip(f(Xt), 0, mt["Emax"]); e = np.abs(p - yt)
                    rows.append(dict(n_garages=ng, n_nights=nd, rep=rep, n_train=int(sel.sum()), model=name,
                                     MAE=float(e.mean()), MAE_deep=float(e[deep].mean()), MAE_lowSOH=float(e[low].mean())))
            print(ng, nd, pd.DataFrame(rows)[lambda d: (d.n_garages == ng) & (d.n_nights == nd)].groupby("model").MAE.mean().round(3).to_dict(), flush=True)
            pd.DataFrame(rows).to_csv(os.path.join(OUT, "r3_small.csv"), index=False)


if __name__ == "__main__":
    {"base": main_base, "shift": main_shift, "small": main_small}[sys.argv[1]]()
