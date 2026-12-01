"""Task B: surrogate of the network and transformer response (OpenDSS + harmonics + IEEE C57.91/C57.110).

Inputs per simulated window (12:00-12:00): the hourly garage demand (24 values), the hourly load of
the garage DT's other customers (24), the hourly ambient temperature (24), and the numbers of
diode-bridge and PFC chargers. Outputs: daily equivalent ageing (log10 F_EQA), maximum hot-spot
temperature, minimum garage voltage, maximum VUF, maximum DT loading, garage-line neutral current,
feeder losses (kWh) and LV-line losses.
Training data: physics runs of results/v2/runs. Split by GARAGE (vehicles, batteries, drivers):
  train  = taskB_g101..g116 and rep_g201..g208
  val    = taskB_g117..g120 and rep_g209..g210 (early stopping)
  test   = main_* runs (the case-study garage, all strategies and technologies)
  stress = stress80_* and stress100_* (case-study garage, DT preloaded; outside the main operating range)
Other runs of the case-study garage (Pareto, location, LV length, phases, N) are used for nothing: they
would leak the test garage or vary quantities that are not inputs. The weather and national-load year
is the same in all runs, so the split tests new garages, not new years.
Extreme-condition errors: the 5 % of test windows with the highest DT loading.
The surrogate is a screening tool. Every result reported in the paper is computed with the physics model.
"""
import csv, glob, json, os, re, time, pickle
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "results", "v2", "runs")
OUT = os.path.join(ROOT, "results", "v2", "ml")
TARGETS = [("logFEQA", "log10 daily F_EQA"), ("thH_max", "max hot-spot (degC)"), ("Vgar_min", "min garage V (pu)"),
           ("VUF_max", "max VUF (%)"), ("Sdt_max", "max DT loading (pu)"), ("In_lv_max", "max neutral current (A)"),
           ("Ploss_kwh", "feeder losses (kWh)"), ("Plv_loss_kwh", "LV-line losses (kWh)")]


def hourly(x):
    return x.reshape(x.shape[0], 24, 4).mean(axis=2)


def load_runs():
    X, Y, grp, names = [], [], [], []
    share = None
    for js in sorted(glob.glob(os.path.join(RUNS, "*.json"))):
        s = json.load(open(js)); name = s["name"]
        if s["strategy"] == "NOEV" or split_of(name) is None:
            continue
        prof = np.load(js.replace(".json", "_prof.npz"))
        with open(js.replace(".json", "_days.csv")) as f:
            days = list(csv.DictReader(f))
        if share is None:
            from feeder_dss import Feeder
            F = Feeder(); share = F.share[F.ig]
        other = s["P_mean"] * share * s["other_scale"] * hourly(prof["base"])
        x = np.c_[hourly(prof["Pg"]), other, hourly(prof["th"]), np.full((len(days), 1), s["n_A"]), np.full((len(days), 1), s["n_B"])]
        y = np.array([[np.log10(max(float(r["FEQA"]), 1e-12)), float(r["thH_max"]), float(r["Vgar_min"]), float(r["VUF_max"]),
                       float(r["Sdt_max"]), float(r["In_lv_max"]), float(r["Ploss_kwh"]), float(r["Plv_loss_kwh"])] for r in days])
        X.append(x); Y.append(y); names.append(name); grp += [name] * len(days)
    return np.vstack(X), np.vstack(Y), np.array(grp), names


def split_of(name):
    if name.startswith("main_"):
        return "test"
    if name.startswith("stress"):
        return "stress"
    m = re.match(r"(taskB|rep)_g(\d+)_", name)
    if m:
        g = int(m.group(2))
        if g > 210:          # the replicates added later are not used for the surrogate
            return None
        return "val" if (117 <= g <= 120 or g in (209, 210)) else "train"
    return None


def run():
    from sklearn.linear_model import Ridge
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.neural_network import MLPRegressor
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    import xgboost as xgb
    os.makedirs(OUT, exist_ok=True)
    X, Y, grp, names = load_runs()
    sp = np.array([split_of(g) for g in grp])
    tr, va, te, st = sp == "train", sp == "val", sp == "test", sp == "stress"
    print("windows: train %d, val %d, test %d, stress %d (runs %d)" % (tr.sum(), va.sum(), te.sum(), st.sum(), len(names)))
    json.dump({k: dict(windows=int((sp == k).sum()), runs=sum(split_of(n) == k for n in names)) for k in ("train", "val", "test", "stress")},
              open(os.path.join(OUT, "taskB_split.json"), "w"), indent=1)
    rows = []; best = {}
    ext = np.zeros(len(Y), bool)
    thr = np.percentile(Y[te, 4], 95); ext[te] = Y[te, 4] >= thr
    for j, (tname, tlab) in enumerate(TARGETS):
        y = Y[:, j]
        models = {
            "Ridge": make_pipeline(StandardScaler(), Ridge(alpha=1.0)),
            "Random forest": RandomForestRegressor(n_estimators=300, min_samples_leaf=3, n_jobs=-1, random_state=1),
            "MLP": make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=(128, 64), early_stopping=True, max_iter=800, random_state=1)),
            "XGBoost": xgb.XGBRegressor(n_estimators=800, max_depth=6, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8,
                                        random_state=1, n_jobs=8, early_stopping_rounds=50)}
        for mname, m in models.items():
            t = time.time()
            if mname == "XGBoost":
                m.fit(X[tr], y[tr], eval_set=[(X[va], y[va])], verbose=False)
            else:
                m.fit(X[tr], y[tr])
            fit = time.time() - t
            for split, msk in (("val", va), ("test", te), ("test_extreme", ext), ("stress", st)):
                t = time.time(); p = m.predict(X[msk]); inf = (time.time() - t) / max(msk.sum(), 1)
                e = p - y[msk]
                r2 = 1 - (e ** 2).sum() / max(((y[msk] - y[msk].mean()) ** 2).sum(), 1e-12)
                rows.append(dict(target=tname, label=tlab, model=mname, split=split, n=int(msk.sum()), MAE=np.abs(e).mean(),
                                 RMSE=np.sqrt((e ** 2).mean()), R2=r2, fit_s=fit, infer_ms=1e3 * inf))
            if mname == "XGBoost":
                best[tname] = m
    with open(os.path.join(OUT, "taskB_metrics.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
    # SHAP of the ageing surrogate, grouped by input block (garage demand / other load / temperature / chargers)
    import shap
    rs = np.random.default_rng(0); sub = rs.choice(np.nonzero(te)[0], min(3000, te.sum()), replace=False)
    sv = shap.TreeExplainer(best["logFEQA"]).shap_values(X[sub])
    blocks = {"garage demand": slice(0, 24), "other DT load": slice(24, 48), "ambient temperature": slice(48, 72), "charger counts": slice(72, 74)}
    srows = [dict(block=b, mean_abs_shap=float(np.abs(sv[:, sl]).sum(axis=1).mean())) for b, sl in blocks.items()]
    hrs = [(12 + h) % 24 for h in range(24)]
    for h in range(24):
        srows.append(dict(block=f"garage demand {hrs[h]:02d}h", mean_abs_shap=float(np.abs(sv[:, h]).mean())))
        srows.append(dict(block=f"temperature {hrs[h]:02d}h", mean_abs_shap=float(np.abs(sv[:, 48 + h]).mean())))
    with open(os.path.join(OUT, "taskB_shap.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(srows[0])); w.writeheader(); w.writerows(srows)
    pickle.dump(best, open(os.path.join(OUT, "taskB_models.pkl"), "wb"))
    # speed: physics time per window from the run logs
    rt = [json.load(open(os.path.join(RUNS, n + ".json")))["runtime_s"] / 365 for n in names]
    json.dump(dict(physics_s_per_window_median=float(np.median(rt)),
                   surrogate_ms_per_window=float(np.median([r["infer_ms"] for r in rows if r["model"] == "XGBoost" and r["split"] == "test"]))),
              open(os.path.join(OUT, "taskB_speed.json"), "w"), indent=1)
    return rows


if __name__ == "__main__":
    run()
