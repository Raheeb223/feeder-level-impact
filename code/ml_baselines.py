"""Revision 3: further forecast baselines for the planner, all from information available at plug-in.

  RATIO  nameplate energy x the vehicle's running ratio (mean of the last 7 nights of energy / nameplate energy);
         quantile from the empirical distribution of the log residual on the training garages
  EWMA   the same with an exponentially smoothed ratio (alpha = 0.3), an online SOH filter
  LRP    linear regression on the planner's inputs (energy and plug-out), with split-conformal residual quantiles
         from the validation garages
  MLA    the PI-XGBoost quantiles with online adaptive calibration (quantile tracking, Gibbs and Candes 2021;
         Angelopoulos et al. 2023): after each night the garage's offset moves by gamma x (miss rate - target)
Plug-out quantiles: RATIO and EWMA use the 7-night mean plus the empirical residual quantile; LRP its own
regression; MLA the XGBoost quantile with tracking. The first 7 nights use the nameplate energy and 07:00,
as for every planner.
Usage: python ml_baselines.py prep   (fits and stores results/v2/ml/baselines.pkl)"""
import os, pickle, sys
import numpy as np
import params_v2 as PV
import ml_forecast as MF

OUT = MF.OUT
ALPHA = 0.3
GAM_E = 0.05          # log units per night per unit miss-rate error
GAM_D = 0.25          # h per night per unit miss-rate error
QE = (0.5, 0.9, 0.95, 0.98, 0.99)
QD = (0.005, 0.02, 0.05, 0.1, 0.25, 0.5)


def add_ewma(rows):
    by = {}
    for r in rows:
        by.setdefault(r["k"], []).append(r)
    for L in by.values():
        L.sort(key=lambda r: r["d"]); m = np.nan
        for r in L:
            r["ratio_ewma"] = m
            x = r["E_need"] / max(r["E_phys"], 0.05)
            m = x if not np.isfinite(m) else ALPHA * x + (1 - ALPHA) * m
    return rows


def _rows(gs):
    R = []
    for g in gs:
        R += add_ewma(MF.vehicle_nights(g))
    return [r for r in R if r["d"] >= MF.LAG]


def prep():
    from sklearn.linear_model import LinearRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.impute import SimpleImputer
    tr = _rows(MF.G_TRAIN); va = _rows(MF.G_VAL)
    P = {}
    for kind, f in (("RATIO", "ratio_mean7"), ("EWMA", "ratio_ewma")):
        res = np.log(np.array([r["E_need"] for r in tr]) / np.maximum(np.array([r["E_phys"] * r[f] for r in tr]), 1e-3))
        P[kind] = {q: float(np.quantile(res, q)) for q in QE}
    dres = np.array([r["dep"] - r["dep_mean7"] for r in tr])
    P["DEP"] = {q: float(np.quantile(dres, q)) for q in QD}
    X = np.array([[r[f] for f in MF.FEAT] for r in tr]); Xv = np.array([[r[f] for f in MF.FEAT] for r in va])
    mk = lambda: make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), LinearRegression())
    lrE = mk().fit(X, [r["E_need"] for r in tr]); lrD = mk().fit(X, [r["dep"] for r in tr])
    rE = np.array([r["E_need"] for r in va]) - lrE.predict(Xv); rD = np.array([r["dep"] for r in va]) - lrD.predict(Xv)
    n = len(rE)
    cq = lambda r, q: float(np.quantile(r, min(np.ceil((n + 1) * q) / n, 1.0)) if q >= 0.5 else np.quantile(r, np.floor((n + 1) * q) / n))
    P["LRP"] = dict(E=lrE, D=lrD, qE={q: cq(rE, q) for q in QE}, qD={q: cq(rD, q) for q in QD})
    pickle.dump(P, open(os.path.join(OUT, "baselines.pkl"), "wb"))
    return P


def forecasts(kind, g=0, n=None, n_li=None, qE=None, qD=None, nd=365, charger="native", return_rows=False):
    qE = PV.v("q_E") if qE is None else qE; qD = PV.v("q_dep") if qD is None else qD
    P = pickle.load(open(os.path.join(OUT, "baselines.pkl"), "rb"))
    rows = add_ewma(MF.vehicle_nights(g, n=n, n_li=n_li, nd=nd, charger=charger))
    nv = max(r["k"] for r in rows) + 1
    E = np.zeros((nv, nd)); D = np.zeros((nv, nd))
    if kind in ("RATIO", "EWMA"):
        f = "ratio_mean7" if kind == "RATIO" else "ratio_ewma"
        for r in rows:
            E[r["k"], r["d"]] = r["E_phys"] * r[f] * np.exp(P[kind][qE]) if r["d"] >= MF.LAG else np.nan
            D[r["k"], r["d"]] = r["dep_mean7"] + P["DEP"][qD] if r["d"] >= MF.LAG else np.nan
    elif kind == "LRP":
        X = np.array([[r[f] for f in MF.FEAT] for r in rows])
        pe = P["LRP"]["E"].predict(X) + P["LRP"]["qE"][qE]; pd_ = P["LRP"]["D"].predict(X) + P["LRP"]["qD"][qD]
        for r, e, dd in zip(rows, pe, pd_):
            E[r["k"], r["d"]] = e; D[r["k"], r["d"]] = dd
    elif kind == "MLA":
        F = MF.forecasts_for(g=g, n=n, n_li=n_li, qE=qE, qD=qD, nd=nd, charger=charger)
        E0, D0 = F["E_q"], F["dep_q"]
        Et = np.zeros((nv, nd)); Dt = np.zeros((nv, nd))
        for r in rows:
            Et[r["k"], r["d"]] = r["E_need"]; Dt[r["k"], r["d"]] = r["dep"]
        dE = 0.0; dD = 0.0
        for d in range(nd):
            if d < MF.LAG:
                E[:, d] = E0[:, d]; D[:, d] = D0[:, d]; continue
            E[:, d] = E0[:, d] * np.exp(dE); D[:, d] = D0[:, d] + dD
            # the truth of night d is known before night d + 1 (same idealised history as the ML planner)
            dE += GAM_E * (np.mean(Et[:, d] > E[:, d]) - (1 - qE))
            dD -= GAM_D * (np.mean(Dt[:, d] < D[:, d]) - qD)
    else:
        raise KeyError(kind)
    for r in rows:
        k, d = r["k"], r["d"]
        if d < MF.LAG:
            E[k, d] = r["E_phys"]; D[k, d] = PV.v("dep_naive")
        E[k, d] = min(max(E[k, d], 0.0), r["Emax"])
    out = dict(E_q=E, dep_q=D)
    if return_rows:
        out["rows"] = rows
    return out


if __name__ == "__main__":
    if sys.argv[1:] == ["prep"]:
        P = prep(); print({k: v for k, v in P.items() if k != "LRP"}, P["LRP"]["qE"], P["LRP"]["qD"])
