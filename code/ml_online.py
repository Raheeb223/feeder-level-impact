"""Online forecasting from the run's own charging history (revision; reviewer comment on censored labels).

The planners of ml_forecast.py take their history from an uncontrolled reference in which every night ends
full, so their history features ("energy to full charge" of earlier nights) are not what a garage meter records
once the scheduler lets vehicles leave before cut-off. Here the history is built night by night from the run
itself, in two variants:

  oracle  the true energy to full charge of every earlier night of THIS run (idealised, as in the paper's
          features, but with the carry-over of the coordinated run); the existing PI-XGBoost quantile models
  meter   only what a charger meter records: the delivered grid energy, a cut-off flag (the charger reached
          full charge), plug-in and plug-out times. The energy features use full nights only
          (Efull_mean7, rfull_mean7 = delivered / nameplate-physics energy over the full nights of the last
          seven); the label of the new models is the delivered energy of full nights only (censored nights
          are dropped). The models are trained on metered histories of the training garages operated
          uncontrolled (the history an operator would have before coordination starts).

HISTM is the statistical planner with the same metered information: mean + z sd of the delivered energy of
the full nights among the last seven (at least two), otherwise the nameplate-physics energy.

Usage: python ml_online.py            (builds the metered histories and trains taskA_models_meter.pkl)"""
import csv, os, pickle, sys, time
import numpy as np
import params_v2 as PV
import garage_model as G
from ml_forecast import FEAT, LAG, OUT, G_TRAIN, G_VAL, G_TEST, fit_quantile, pinball

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FEAT_M = ["V", "is_li", "is_B", "Ah_nom", "Pdc", "arr", "dow", "Tamb", "soc_hat", "E_phys",
          "Edel_lag1", "full_lag1", "Edel_lag2", "Efull_mean7", "rfull_mean7", "nfull7",
          "dep_lag1", "dep_mean7", "dep_sd7", "arr_mean7"]
QE = (0.5, 0.9, 0.95, 0.98)
QD = (0.02, 0.05, 0.1, 0.25, 0.5)


def _tm(root=ROOT):
    return np.loadtxt(os.path.join(root, "data", "dhaka_temp.csv"), delimiter=",")


def night_static(v, beh, i, d, Tm, soc0, soc_hat):
    nd = Tm.shape[0]
    hr = int(beh["arr"][i, d]); dd = d + hr // 24
    return dict(V=v.V, is_li=int(v.chem == "LI"), is_B=int(v.charger == "B"), Ah_nom=v.Ah, Pdc=v.Pdc,
                arr=beh["arr"][i, d], dow=(d + 6) % 7, Tamb=Tm[min(dd, nd - 1), hr % 24], soc_hat=soc_hat,
                E_phys=v.energy_to_full(soc_hat, v.C_nom), E_true=v.energy_to_full(soc0),
                Emax=v.energy_to_full(0.0, v.C_nom) / 0.8)


def hist_feats(r, H, mode):
    """r: tonight's static features (dict, updated in place); H: list of earlier nights of this vehicle."""
    j = len(H); lo = max(0, j - LAG); W = H[lo:j]
    D = np.array([h["dep"] for h in W]) if W else np.array([]); A = np.array([h["arr"] for h in W]) if W else np.array([])
    r.update(dep_lag1=D[-1] if j else np.nan, dep_mean7=D.mean() if j else np.nan,
             dep_sd7=D.std() if j >= 2 else np.nan, arr_mean7=A.mean() if j else np.nan)
    if mode == "oracle":
        E = np.array([h["E_true"] for h in W]) if W else np.array([]); Ep = np.array([h["E_phys"] for h in W]) if W else np.array([])
        r.update(E_lag1=E[-1] if j else np.nan, E_lag2=E[-2] if j >= 2 else np.nan, E_mean7=E.mean() if j else np.nan,
                 ratio_mean7=(E / np.maximum(Ep, 0.05)).mean() if j else np.nan)
    else:
        Ed = np.array([h["E_del"] for h in W]) if W else np.array([]); fl = np.array([h["full"] for h in W], bool) if W else np.array([], bool)
        Ep = np.array([h["E_phys"] for h in W]) if W else np.array([])
        r.update(Edel_lag1=Ed[-1] if j else np.nan, full_lag1=float(fl[-1]) if j else np.nan,
                 Edel_lag2=Ed[-2] if j >= 2 else np.nan,
                 Efull_mean7=Ed[fl].mean() if fl.any() else np.nan,
                 rfull_mean7=(Ed[fl] / np.maximum(Ep[fl], 0.05)).mean() if fl.any() else np.nan,
                 nfull7=float(fl.sum()))
    return r


def metered_nights(g, strategy="UNC", nd=365, root=ROOT):
    """Simulate garage g night by night (charging physics only; the power flow does not affect the
    charging of UNC) and return the vehicle-night rows with metered history features."""
    veh = G.make_garage(g); beh = G.behaviour(veh, nd, g); Tm = _tm(root)
    n = len(veh); soc = np.ones(n); H = [[] for _ in range(n)]; rows = []
    sd = np.array([PV.v("socEst_sd_LA") if v.chem == "LA" else PV.v("socEst_sd_LI") for v in veh])
    Z = np.zeros((3, G.T)); th = np.zeros(G.T)
    for d in range(nd):
        soc0 = np.maximum(soc - beh["dod"][:, d], 0.05); sh = np.clip(soc0 + sd * beh["z"][:, d], 0.0, 0.98)
        R = []
        for i, v in enumerate(veh):
            r = night_static(v, beh, i, d, Tm, soc0[i], sh[i]); r.update(g=g, k=i, d=d)
            hist_feats(r, H[i], "meter"); R.append(r)
        sim = G.simulate_day(veh, beh, d, strategy, soc, Z, th, None)
        soc = sim["soc_end"]
        for i, r in enumerate(R):
            r.update(E_del=float(sim["E_del"][i]), full=bool(soc[i] >= 0.999), dep=float(beh["dep"][i, d]))
            H[i].append(dict(E_del=r["E_del"], full=r["full"], E_phys=r["E_phys"], E_true=r["E_true"],
                             dep=r["dep"], arr=r["arr"]))
            rows.append(r)
    return rows


class Online:
    """Fills forecast['E_q'][:, d] and forecast['dep_q'][:, d] before night d from the run's own history."""

    def __init__(self, ev, mode, qE=None, qD=None, kind="ML", root=ROOT):
        self.veh, self.beh, self.mode, self.kind = ev.veh, ev.beh, mode, kind
        self.Tm = _tm(root); self.n = len(self.veh)
        self.qE = PV.v("q_E") if qE is None else qE; self.qD = PV.v("q_dep") if qD is None else qD
        self.sd = np.array([PV.v("socEst_sd_LA") if v.chem == "LA" else PV.v("socEst_sd_LI") for v in self.veh])
        self.H = [[] for _ in range(self.n)]; self.R = None
        if kind == "ML":
            P = pickle.load(open(os.path.join(OUT, "taskA_models.pkl" if mode == "oracle" else "taskA_models_meter.pkl"), "rb"))
            self.feat = FEAT if mode == "oracle" else FEAT_M
            self.mE = P["qmods"][("E", self.qE)]; self.mD = P["qmods"][("D", self.qD)]

    def new_forecast(self, nd):
        return dict(E_q=np.zeros((self.n, nd)), dep_q=np.zeros((self.n, nd)))

    def before(self, d, soc_start, fc):
        soc0 = np.maximum(soc_start - self.beh["dod"][:, d], 0.05)
        sh = np.clip(soc0 + self.sd * self.beh["z"][:, d], 0.0, 0.98)
        R = [night_static(v, self.beh, i, d, self.Tm, soc0[i], sh[i]) for i, v in enumerate(self.veh)]
        self.R = R
        if d < LAG:
            for i, r in enumerate(R):
                fc["E_q"][i, d] = r["E_phys"]; fc["dep_q"][i, d] = PV.v("dep_naive")
            return
        if self.kind == "HIST":
            from scipy.stats import norm
            for i, r in enumerate(R):
                W = self.H[i][-LAG:]
                D = np.array([h["dep"] for h in W])
                fc["dep_q"][i, d] = D.mean() + norm.ppf(self.qD) * D.std(ddof=1)
                E = np.array([h["E_del"] for h in W if h["full"]])
                e = E.mean() + norm.ppf(self.qE) * E.std(ddof=1) if len(E) >= 2 else r["E_phys"]
                fc["E_q"][i, d] = min(max(e, 0.0), r["Emax"])
            return
        for i, r in enumerate(R):
            hist_feats(r, self.H[i], self.mode)
        X = np.array([[r[f] for f in self.feat] for r in R], float)
        pE = self.mE.predict(X) * np.array([r["E_phys"] for r in R]); pD = self.mD.predict(X)
        for i, r in enumerate(R):
            fc["E_q"][i, d] = min(max(pE[i], 0.0), r["Emax"]); fc["dep_q"][i, d] = pD[i]

    def after(self, d, sim):
        for i, r in enumerate(self.R):
            self.H[i].append(dict(E_del=float(sim["E_del"][i]), full=bool(sim["soc_end"][i] >= 0.999), E_phys=r["E_phys"],
                                  E_true=r["E_true"], dep=float(self.beh["dep"][i, d]), arr=r["arr"]))


def _rows(g):
    return metered_nights(g)


def train(root=ROOT):
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(int(os.environ.get("NPROC", 12))) as p:
        allr = p.map(_rows, list(G_TRAIN) + list(G_VAL) + list(G_TEST), chunksize=1)
    by = {}
    for g, rows in zip(list(G_TRAIN) + list(G_VAL) + list(G_TEST), allr):
        by[g] = rows
    print("metered histories: %.0f s" % (time.time() - t0), flush=True)

    def xy(gs, full_only):
        R = [r for g in gs for r in by[g] if r["d"] >= LAG and (r["full"] or not full_only)]
        X = np.array([[r[f] for f in FEAT_M] for r in R], float)
        return X, R
    Xtr, Rtr = xy(G_TRAIN, True); Xva, Rva = xy(G_VAL, True)
    yEtr = np.array([r["E_del"] for r in Rtr]); yEva = np.array([r["E_del"] for r in Rva])
    Eptr = np.array([r["E_phys"] for r in Rtr]); Epva = np.array([r["E_phys"] for r in Rva])
    XtrD, RtrD = xy(G_TRAIN, False); XvaD, RvaD = xy(G_VAL, False)
    yDtr = np.array([r["dep"] for r in RtrD]); yDva = np.array([r["dep"] for r in RvaD])
    qmods = {}
    for a in QE:
        qmods[("E", a)] = fit_quantile(Xtr, yEtr, Xva, yEva, a, Eptr, Epva)
    for a in QD:
        qmods[("D", a)] = fit_quantile(XtrD, yDtr, XvaD, yDva, a)
    pickle.dump(dict(qmods=qmods, FEAT=FEAT_M), open(os.path.join(OUT, "taskA_models_meter.pkl"), "wb"))
    # accuracy on the test garages (all nights, against the TRUE energy to full charge), both feature sets
    P0 = pickle.load(open(os.path.join(OUT, "taskA_models.pkl"), "rb"))
    Xte, Rte = xy(G_TEST, False)
    yT = np.array([r["E_true"] for r in Rte]); Ep = np.array([r["E_phys"] for r in Rte])
    cens = np.array([not r["full"] for r in Rte])
    out = []
    for a in QE:
        q = qmods[("E", a)].predict(Xte) * Ep
        out.append(dict(model="meter", alpha=a, coverage=float((yT <= q).mean()), pinball=pinball(yT, q, a),
                        MAE=float(np.abs(q - yT).mean()) if a == 0.5 else np.nan, share_censored_train=float(
                            np.mean([not r["full"] for g in G_TRAIN for r in by[g] if r["d"] >= LAG]))))
    # oracle features on the same nights (true energy history of the same uncontrolled operation)
    Xo = []
    for g in G_TEST:
        rows = by[g]; n = max(r["k"] for r in rows) + 1
        H = [[] for _ in range(n)]
        for r in sorted(rows, key=lambda r: (r["d"], r["k"])):
            if r["d"] >= LAG:
                q = dict(r); hist_feats(q, H[r["k"]], "oracle"); Xo.append(((g, r["d"], r["k"]), [q[f] for f in FEAT]))
            H[r["k"]].append(dict(E_true=r["E_true"], E_phys=r["E_phys"], dep=r["dep"], arr=r["arr"]))
    Xo = dict(Xo)
    XO = np.array([Xo[(r["g"], r["d"], r["k"])] for r in Rte], float)
    for a in (0.5, 0.9, 0.95, 0.98):
        if ("E", a) not in P0["qmods"]:
            continue
        q = P0["qmods"][("E", a)].predict(XO) * Ep
        out.append(dict(model="oracle", alpha=a, coverage=float((yT <= q).mean()), pinball=pinball(yT, q, a),
                        MAE=float(np.abs(q - yT).mean()) if a == 0.5 else np.nan, share_censored_train=0.0))
    with open(os.path.join(OUT, "taskA_meter_accuracy.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
    for o in out:
        print(o)
    print("censored share of the test nights (UNC): %.3f" % cens.mean())
    print("done in %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    train()
