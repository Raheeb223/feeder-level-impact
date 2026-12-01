"""Forecasting method on real charging sessions (shared residential garages, Norway; Soerensen et al. 2024, CC BY 4.0,
doi:10.5281/zenodo.12730566, Dataset 1: plug-in, plug-out and energy of 35,377 sessions of 267 user IDs).

Purpose: a test of the history-based part of the forecast on real drivers. The vehicles are cars, not E3Ws; battery
state and nameplate are not used (the dataset only has predicted values), so the physics-informed model cannot be built.
Protocol (fixed before the first run):
  sessions  plug-in 14:00-04:00, connection 1-24 h, energy > 0.5 kWh; at least 7 earlier such sessions of the same user
  split     by user, 60/20/20 % train/validation/test, ten random splits (seeds 1-10)
  targets   session energy (kWh) and plug-out time (hours after the midday before plug-in)
  models    persistence, mean of the last 7 sessions, linear regression, XGBoost (hyper-parameters of ml_forecast.py)
  quantiles 0.9 energy and 0.1 plug-out: XGBoost (pinball loss) and the statistical forecast (mean +- z sd of the last 7)
Output: results/v2/ml/real_sessions.csv (per split) and real_sessions_summary.json
Usage: python forecast_real.py          (downloads the file if it is missing)"""
import json, os, urllib.request
import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSV = os.path.join(ROOT, "data", "raw_evsessions", "Dataset1_charging_reports.csv")
URL = "https://zenodo.org/api/records/12730566/files/Dataset1_charging_reports.csv/content"
OUT = os.path.join(ROOT, "results", "v2", "ml")
LAG = 7
FEAT = ["arr", "dow", "gap", "E_lag1", "E_lag2", "E_mean7", "E_sd7", "E_max7", "dep_lag1", "dep_mean7", "dep_sd7", "arr_mean7", "n_hist"]


def load():
    if not os.path.exists(CSV):
        os.makedirs(os.path.dirname(CSV), exist_ok=True)
        urllib.request.urlretrieve(URL, CSV)
    d = pd.read_csv(CSV, sep=";", decimal=",")
    n0 = len(d), d.user_id.nunique()
    d["a"] = pd.to_datetime(d.plugin_time); d["b"] = pd.to_datetime(d.plugout_time)
    d = d.dropna(subset=["b"])
    h = d.a.dt.hour + d.a.dt.minute / 60
    con = (d.b - d.a).dt.total_seconds() / 3600
    d = d[((h >= 14) | (h < 4)) & con.between(1, 24) & (d.energy_session > 0.5)].copy()
    day = (d.a - pd.to_timedelta(12, "h")).dt.normalize()                  # midday-to-midday night
    noon = day + pd.to_timedelta(12, "h")
    d["arr"] = (d.a - noon).dt.total_seconds() / 3600; d["dep"] = (d.b - noon).dt.total_seconds() / 3600
    d["dow"] = day.dt.dayofweek; d["E"] = d.energy_session
    rows = []
    for u, g in d.sort_values("a").groupby("user_id"):
        E = g.E.to_numpy(); D = g.dep.to_numpy(); A = g.arr.to_numpy(); ta = g.a.to_numpy(); tb = g.b.to_numpy(); dw = g.dow.to_numpy()
        for j in range(LAG, len(g)):
            e, p = E[j - LAG:j], D[j - LAG:j]
            rows.append((u, E[j], D[j], A[j], dw[j], (ta[j] - tb[j - 1]) / np.timedelta64(1, "h"), E[j - 1], E[j - 2], e.mean(), e.std(ddof=1),
                         e.max(), D[j - 1], p.mean(), p.std(ddof=1), A[j - LAG:j].mean(), j))
    return pd.DataFrame(rows, columns=["user", "E", "D"] + FEAT), n0


def xgbr(**k):
    import xgboost as xgb
    return xgb.XGBRegressor(learning_rate=0.05, subsample=0.8, colsample_bytree=0.8, n_estimators=600, n_jobs=1, early_stopping_rounds=50, **k)


def mae(y, p):
    return float(np.abs(y - p).mean())


def r2(y, p):
    return float(1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum())


def pin(y, q, a):
    e = y - q
    return float(np.mean(np.maximum(a * e, (a - 1) * e)))


def split_run(d, seed):
    from sklearn.linear_model import LinearRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    u = np.array(sorted(d.user.unique())); np.random.default_rng(seed).shuffle(u)
    n = len(u); tr = d[d.user.isin(u[:int(.6 * n)])]; va = d[d.user.isin(u[int(.6 * n):int(.8 * n)])]; te = d[d.user.isin(u[int(.8 * n):])]
    X, Xv, Xt = (x[FEAT].to_numpy(float) for x in (tr, va, te))
    out = dict(seed=seed, n_train=len(tr), n_test=len(te), users_test=te.user.nunique())
    for tgt, lag, mean, sd, qa in (("E", "E_lag1", "E_mean7", "E_sd7", 0.9), ("D", "dep_lag1", "dep_mean7", "dep_sd7", 0.1)):
        y, yv, yt = tr[tgt].to_numpy(), va[tgt].to_numpy(), te[tgt].to_numpy()
        lr = make_pipeline(StandardScaler(), LinearRegression()).fit(X, y)
        xg = xgbr(max_depth=6 if tgt == "E" else 4, random_state=1).fit(X, y, eval_set=[(Xv, yv)], verbose=False)
        for nm, p in (("pers", te[lag].to_numpy()), ("mean7", te[mean].to_numpy()), ("lr", lr.predict(Xt)), ("xgb", xg.predict(Xt))):
            out[f"{tgt}_{nm}_mae"] = mae(yt, p); out[f"{tgt}_{nm}_r2"] = r2(yt, p)
        q = xgbr(objective="reg:quantileerror", quantile_alpha=qa, max_depth=5, random_state=1).fit(X, y, eval_set=[(Xv, yv)], verbose=False).predict(Xt)
        s = te[mean].to_numpy() + norm.ppf(qa) * te[sd].to_numpy()
        if tgt == "E":
            s = np.maximum(s, 0)
        out[f"{tgt}_qml_cov"] = float((yt <= q).mean()); out[f"{tgt}_qst_cov"] = float((yt <= s).mean())
        out[f"{tgt}_qml_pin"] = pin(yt, q, qa); out[f"{tgt}_qst_pin"] = pin(yt, s, qa)
    return out


if __name__ == "__main__":
    d, n0 = load()
    R = pd.DataFrame([split_run(d, s) for s in range(1, 11)])
    os.makedirs(OUT, exist_ok=True)
    R.to_csv(os.path.join(OUT, "real_sessions.csv"), index=False)
    S = dict(sessions_raw=n0[0], users_raw=n0[1], sessions_used=len(d), users_used=int(d.user.nunique()),
             mean_energy=float(d.E.mean()), **{k: float(R[k].mean()) for k in R.columns if k not in ("seed",)},
             **{k + "_sd": float(R[k].std(ddof=1)) for k in R.columns if k not in ("seed",)},
             n_xgb_beats_lr=int((R.E_xgb_mae < R.E_lr_mae).sum()), n_xgb_beats_mean=int((R.E_xgb_mae < R.E_mean7_mae).sum()),
             n_xgb_beats_mean_D=int((R.D_xgb_mae < R.D_mean7_mae).sum()), n_qml_beats_E=int((R.E_qml_pin < R.E_qst_pin).sum()),
             n_qml_beats_D=int((R.D_qml_pin < R.D_qst_pin).sum()))
    json.dump(S, open(os.path.join(OUT, "real_sessions_summary.json"), "w"), indent=1)
    print(json.dumps(S, indent=1))
