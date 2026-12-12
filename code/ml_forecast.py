"""Task A: forecasting of each vehicle's charging need at plug-in (physics-informed ML).

Targets per vehicle-night: E_need (grid kWh to full charge, from the charging physics) and the plug-out
time. Information at plug-in: vehicle nameplate data (pack voltage, chemistry, charger, nameplate Ah and
charger rating), the plug-in time, the noisy SOC estimate, the ambient temperature, the day of the
week and the vehicle's own history (energy taken and plug-out times of earlier nights, logged by the
charger meter). The battery state of health is NOT known to the operator. It is what history-based
models can learn and nameplate physics cannot.

Physics-informed model (PI-XGB): E_need = E_phys x kappa. E_phys is the nameplate-physics energy from
the SOC estimate (integral of 1/(eta_ch eta_bat) over SOC x nameplate capacity). XGBoost learns the
correction factor kappa from history features, with a monotone constraint. The prediction is
projected onto the physical bounds [0, energy from SOC = 0 with nameplate capacity / min efficiency].

Data split (no leakage): synthetic garages 1-40 train, 41-50 validation (model and hyper-parameter
choice), 51-60 independent test. Garage 0 (case study) is used only for deployment. Its first 7
nights use the physics-only forecast.
All data are SIMULATED from the behaviour model (params_v2); no measured fleet data exist.
"""
import csv, json, os, time, pickle
import numpy as np
import params_v2 as PV
import garage_model as G

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "v2", "ml")
LAG = 7
G_TRAIN = range(1, 41); G_VAL = range(41, 51); G_TEST = range(51, 61)
FEAT = ["V", "is_li", "is_B", "Ah_nom", "Pdc", "arr", "dow", "Tamb", "soc_hat", "E_phys",
        "E_lag1", "E_lag2", "E_mean7", "ratio_mean7", "dep_lag1", "dep_mean7", "dep_sd7", "arr_mean7"]


def vehicle_nights(g, n=None, n_li=None, nd=365, root=ROOT, charger="native"):
    """Per vehicle-night records of garage g (uncontrolled reference: every vehicle ends full)."""
    veh = G.make_garage(g, n=n, n_li=n_li, charger=charger)
    beh = G.behaviour(veh, nd, g)
    Tm = np.loadtxt(os.path.join(root, "data", "dhaka_temp.csv"), delimiter=",")
    rows = []
    for i, v in enumerate(veh):
        sd = PV.v("socEst_sd_LA") if v.chem == "LA" else PV.v("socEst_sd_LI")
        soc0 = np.maximum(1 - beh["dod"][i], 0.05)
        sh = np.clip(soc0 + G.soc_bias(v.chem) + sd * beh["z"][i], 0, 0.98)
        En = np.array([v.energy_to_full(s) for s in soc0])
        Ep = np.array([v.energy_to_full(s, v.C_nom) for s in sh])
        for d in range(nd):
            hr = int(beh["arr"][i, d]); dd = d + hr // 24
            rows.append(dict(g=g, k=i, d=d, V=v.V, is_li=int(v.chem == "LI"), is_B=int(v.charger == "B"),
                             Ah_nom=v.Ah, Pdc=v.Pdc, arr=beh["arr"][i, d], dow=(d + 6) % 7,   # 1 Jan 2023 = Sunday
                             Tamb=Tm[min(dd, nd - 1), hr % 24], soc_hat=sh[d], E_phys=Ep[d], E_need=En[d],
                             dep=beh["dep"][i, d], SOH=v.SOH, Emax=v.energy_to_full(0.0, v.C_nom) / 0.8))
    # history features (only information available before the night)
    by = {}
    for r in rows:
        by.setdefault(r["k"], []).append(r)
    for k, L in by.items():
        L.sort(key=lambda r: r["d"])
        E = np.array([r["E_need"] for r in L]); Ep = np.array([r["E_phys"] for r in L])
        D = np.array([r["dep"] for r in L]); A = np.array([r["arr"] for r in L])
        for j, r in enumerate(L):
            lo = max(0, j - LAG)
            if j == 0:
                r.update(E_lag1=np.nan, E_lag2=np.nan, E_mean7=np.nan, ratio_mean7=np.nan, dep_lag1=np.nan,
                         dep_mean7=np.nan, dep_sd7=np.nan, arr_mean7=np.nan)
                continue
            r.update(E_lag1=E[j - 1], E_lag2=E[j - 2] if j >= 2 else np.nan, E_mean7=E[lo:j].mean(),
                     ratio_mean7=(E[lo:j] / np.maximum(Ep[lo:j], 0.05)).mean(), dep_lag1=D[j - 1],
                     dep_mean7=D[lo:j].mean(), dep_sd7=D[lo:j].std() if j >= 2 else np.nan, arr_mean7=A[lo:j].mean())
    return rows


def to_xy(rows, min_hist=LAG):
    R = [r for r in rows if r["d"] >= min_hist]
    X = np.array([[r[f] for f in FEAT] for r in R], float)
    yE = np.array([r["E_need"] for r in R]); yD = np.array([r["dep"] for r in R])
    meta = dict(g=np.array([r["g"] for r in R]), d=np.array([r["d"] for r in R]), k=np.array([r["k"] for r in R]),
                Ephys=np.array([r["E_phys"] for r in R]), Emax=np.array([r["Emax"] for r in R]),
                SOH=np.array([r["SOH"] for r in R]))
    return X, yE, yD, meta


def metrics(y, p, mask_mape=None):
    e = p - y
    mae = np.abs(e).mean(); rmse = np.sqrt((e ** 2).mean()); r2 = 1 - (e ** 2).sum() / ((y - y.mean()) ** 2).sum()
    m = y >= 1.0 if mask_mape is None else mask_mape
    mape = 100 * np.abs(e[m] / y[m]).mean() if m.any() else np.nan
    return dict(MAE=mae, RMSE=rmse, R2=r2, MAPE=mape)


def pinball(y, q, a):
    e = y - q
    return np.mean(np.maximum(a * e, (a - 1) * e))


def build(root=ROOT):
    os.makedirs(OUT, exist_ok=True)
    data = {}
    for name, gs in (("train", G_TRAIN), ("val", G_VAL), ("test", G_TEST), ("deploy", [0])):
        rows = []
        for g in gs:
            rows += vehicle_nights(g)
        data[name] = to_xy(rows)
    return data


def fit_models(Xtr, ytr, Ephys_tr, Xva, yva, Ephys_va, seed=1):
    """Fits the candidate models for E_need; returns dict name -> (predict_fn, fit_time_s)."""
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.linear_model import LinearRegression
    from sklearn.svm import SVR
    from sklearn.neural_network import MLPRegressor
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.impute import SimpleImputer
    import xgboost as xgb
    iE = FEAT.index("E_phys"); iL1 = FEAT.index("E_lag1"); iM7 = FEAT.index("E_mean7")
    M = {}
    M["Persistence"] = (lambda X: X[:, iL1], 0.0)
    M["Mean-7"] = (lambda X: X[:, iM7], 0.0)
    M["Physics (nameplate)"] = (lambda X: X[:, iE], 0.0)
    imp = lambda: SimpleImputer(strategy="median")
    t = time.time(); lr = make_pipeline(imp(), StandardScaler(), LinearRegression()).fit(Xtr, ytr)
    M["Linear regression"] = (lr.predict, time.time() - t)
    t = time.time(); rf = make_pipeline(imp(), RandomForestRegressor(n_estimators=300, min_samples_leaf=5, n_jobs=-1, random_state=seed)).fit(Xtr, ytr)
    M["Random forest"] = (rf.predict, time.time() - t)
    # SVR on a 20k subsample (kernel cost O(n^2))
    rs = np.random.default_rng(seed); sub = rs.choice(len(ytr), min(20000, len(ytr)), replace=False)
    t = time.time(); sv = make_pipeline(imp(), StandardScaler(), SVR(C=10.0, epsilon=0.05, gamma="scale")).fit(Xtr[sub], ytr[sub])
    M["SVR (RBF)"] = (sv.predict, time.time() - t)
    t = time.time(); mlp = make_pipeline(imp(), StandardScaler(), MLPRegressor(hidden_layer_sizes=(64, 32), early_stopping=True,
                                                                               max_iter=500, random_state=seed)).fit(Xtr, ytr)
    M["MLP"] = (mlp.predict, time.time() - t)
    t = time.time()
    xg = xgb.XGBRegressor(n_estimators=600, max_depth=6, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8,
                          random_state=seed, n_jobs=8, early_stopping_rounds=50)
    xg.fit(Xtr, ytr, eval_set=[(Xva, yva)], verbose=False)
    M["XGBoost"] = (xg.predict, time.time() - t)
    # physics-informed: kappa = E_need / E_phys, monotone non-decreasing in ratio_mean7
    mono = tuple(1 if f == "ratio_mean7" else 0 for f in FEAT)
    t = time.time()
    pi = xgb.XGBRegressor(n_estimators=600, max_depth=5, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8,
                          monotone_constraints=mono, random_state=seed, n_jobs=8, early_stopping_rounds=50)
    pi.fit(Xtr, ytr / np.maximum(Ephys_tr, 0.05), eval_set=[(Xva, yva / np.maximum(Ephys_va, 0.05))], verbose=False)
    M["PI-XGBoost"] = (lambda X: X[:, iE] * pi.predict(X), time.time() - t)
    return M, dict(xgb=xg, pi=pi, rf=rf)


def fit_quantile(Xtr, ytr, Xva, yva, alpha, Ephys_tr=None, Ephys_va=None, seed=1):
    import xgboost as xgb
    if Ephys_tr is not None:
        ytr = ytr / np.maximum(Ephys_tr, 0.05); yva = yva / np.maximum(Ephys_va, 0.05)
    m = xgb.XGBRegressor(objective="reg:quantileerror", quantile_alpha=alpha, n_estimators=600, max_depth=5,
                         learning_rate=0.05, subsample=0.8, colsample_bytree=0.8, random_state=seed, n_jobs=8,
                         early_stopping_rounds=50)
    m.fit(Xtr, ytr, eval_set=[(Xva, yva)], verbose=False)
    return m


def run(root=ROOT):
    t0 = time.time()
    data = build(root)
    Xtr, yEtr, yDtr, mtr = data["train"]; Xva, yEva, yDva, mva = data["val"]
    print("dataset: train %d, val %d, test %d, deploy %d vehicle-nights (%.0f s)" %
          (len(yEtr), len(yEva), len(data["test"][1]), len(data["deploy"][1]), time.time() - t0))
    M, mods = fit_models(Xtr, yEtr, mtr["Ephys"], Xva, yEva, mva["Ephys"])
    rows = []
    for split in ("val", "test", "deploy"):
        X, y, _, m = data[split]
        ext = y >= np.percentile(y, 95)                 # extreme: deepest discharges
        low = m["SOH"] < 0.7                            # strongly aged packs
        for name, (f, ft) in M.items():
            t = time.time(); p = f(X); ti = time.time() - t
            p = np.clip(p, 0, m["Emax"])                # physical projection (all models)
            ok = np.isfinite(p)
            r = dict(split=split, model=name, n=int(ok.sum()), fit_s=ft, infer_us=1e6 * ti / len(y), **metrics(y[ok], p[ok]))
            r.update({f"{k}_ext": v for k, v in metrics(y[ext & ok], p[ext & ok]).items()})
            r.update({f"{k}_lowSOH": v for k, v in metrics(y[low & ok], p[low & ok]).items()})
            rows.append(r)
    keys = list(rows[0])
    with open(os.path.join(OUT, "taskA_energy_metrics.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
    # departure: baselines and XGBoost point/quantile
    import xgboost as xgb
    iD1 = FEAT.index("dep_lag1"); iD7 = FEAT.index("dep_mean7")
    xd = xgb.XGBRegressor(n_estimators=400, max_depth=4, learning_rate=0.05, subsample=0.8, random_state=1, n_jobs=8,
                          early_stopping_rounds=50).fit(Xtr, yDtr, eval_set=[(Xva, yDva)], verbose=False)
    drows = []
    for split in ("val", "test", "deploy"):
        X, _, yD, _ = data[split]
        for name, p in (("Fixed 07:00", np.full(len(yD), PV.v("dep_naive"))), ("Persistence", X[:, iD1]),
                        ("Mean-7", X[:, iD7]), ("XGBoost", xd.predict(X))):
            drows.append(dict(split=split, model=name, **metrics(yD, p, np.zeros(len(yD), bool))))
    with open(os.path.join(OUT, "taskA_departure_metrics.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(drows[0])); w.writeheader(); w.writerows(drows)
    # quantile models used by the planner, with calibration on validation/test
    qE = PV.v("q_E"); qD = PV.v("q_dep")
    qmods = {}
    qrows = []
    for a in sorted({0.5, qE, 0.95, 0.98}):
        qmods[("E", a)] = fit_quantile(Xtr, yEtr, Xva, yEva, a, mtr["Ephys"], mva["Ephys"])
    for a in sorted({qD, 0.02, 0.05, 0.25, 0.5}):
        qmods[("D", a)] = fit_quantile(Xtr, yDtr, Xva, yDva, a)
    for split in ("val", "test", "deploy"):
        X, yE, yD, m = data[split]
        for (kind, a), mod in qmods.items():
            q = mod.predict(X) * (m["Ephys"] if kind == "E" else 1.0)
            y = yE if kind == "E" else yD
            qrows.append(dict(split=split, target=kind, alpha=a, coverage=float((y <= q).mean()), pinball=pinball(y, q, a)))
    with open(os.path.join(OUT, "taskA_quantile_calibration.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(qrows[0])); w.writeheader(); w.writerows(qrows)
    # SHAP (PI-XGBoost correction factor and point XGBoost) on the test split
    import shap
    Xte = data["test"][0]
    rs = np.random.default_rng(0); sub = rs.choice(len(Xte), 3000, replace=False)
    srows = []
    for name, mod in (("PI-XGBoost (kappa)", mods["pi"]), ("XGBoost (E_need)", mods["xgb"])):
        sv = shap.TreeExplainer(mod).shap_values(Xte[sub])
        imp = np.abs(sv).mean(axis=0)
        for f_, v_ in zip(FEAT, imp):
            srows.append(dict(model=name, feature=f_, mean_abs_shap=float(v_)))
    with open(os.path.join(OUT, "taskA_shap.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(srows[0])); w.writeheader(); w.writerows(srows)
    pickle.dump(dict(qmods=qmods, pi=mods["pi"], xgb=mods["xgb"], xd=xd, FEAT=FEAT), open(os.path.join(OUT, "taskA_models.pkl"), "wb"))
    print("Task A done in %.0f s" % (time.time() - t0))
    return rows, drows, qrows


def forecasts_for(g=0, n=None, n_li=None, qE=None, qD=None, nd=365, root=ROOT, charger="native", models="taskA_models.pkl"):
    """Planner inputs for garage g: E_q (n, nd) kWh and dep_q (n, nd) h. The first LAG nights use
    the physics-only energy and the fixed plug-out (no history)."""
    P = pickle.load(open(os.path.join(OUT, models), "rb"))
    qE = PV.v("q_E") if qE is None else qE; qD = PV.v("q_dep") if qD is None else qD
    rows = vehicle_nights(g, n=n, n_li=n_li, nd=nd, root=root, charger=charger)
    veh_n = max(r["k"] for r in rows) + 1
    E = np.zeros((veh_n, nd)); D = np.zeros((veh_n, nd))
    X = np.array([[r[f] for f in FEAT] for r in rows], float)
    mE = P["qmods"].get(("E", qE)); mD = P["qmods"].get(("D", qD))
    if mE is None or mD is None:
        raise KeyError("quantile model not trained for q_E=%s / q_dep=%s" % (qE, qD))
    pE = mE.predict(X) * np.array([r["E_phys"] for r in rows]); pD = mD.predict(X)
    for r, e, dd in zip(rows, pE, pD):
        if r["d"] < LAG:
            e, dd = r["E_phys"], PV.v("dep_naive")
        E[r["k"], r["d"]] = min(max(e, 0.0), r["Emax"]); D[r["k"], r["d"]] = dd
    return dict(E_q=E, dep_q=D)


if __name__ == "__main__":
    run()


def hist_forecasts_for(g=0, n=None, n_li=None, qE=None, qD=None, nd=365, root=ROOT, charger="native"):
    """Statistical (non-ML) planner inputs from the vehicle's own last 7 nights:
    E_q = mean7 + z(qE) sd7 of the energy, dep_q = mean7 + z(qD) sd7 of the plug-out time
    (normal quantiles). Before 7 nights of history: physics-only energy and the fixed plug-out."""
    from scipy.stats import norm
    qE = PV.v("q_E") if qE is None else qE; qD = PV.v("q_dep") if qD is None else qD
    rows = vehicle_nights(g, n=n, n_li=n_li, nd=nd, root=root, charger=charger)
    veh_n = max(r["k"] for r in rows) + 1
    E = np.zeros((veh_n, nd)); D = np.zeros((veh_n, nd))
    by = {}
    for r in rows:
        by.setdefault(r["k"], {})[r["d"]] = r
    for k, L in by.items():
        En = np.array([L[d]["E_need"] for d in range(nd)]); Dp = np.array([L[d]["dep"] for d in range(nd)])
        for d in range(nd):
            if d < LAG:
                E[k, d] = L[d]["E_phys"]; D[k, d] = PV.v("dep_naive"); continue
            e7 = En[d - LAG:d]; d7 = Dp[d - LAG:d]
            E[k, d] = min(max(e7.mean() + norm.ppf(qE) * e7.std(ddof=1), 0.0), L[d]["Emax"])
            D[k, d] = d7.mean() + norm.ppf(qD) * d7.std(ddof=1)
    return dict(E_q=E, dep_q=D)
