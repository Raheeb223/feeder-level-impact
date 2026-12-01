"""Experiment runner (v2): every case x strategy is a year-long run (365 windows) of evaluate_v2.
Runs are independent and executed in parallel processes. Each run writes
results/v2/runs/<name>.json (annual summary) and <name>_days.csv (daily records), plus
<name>_prof.npz (15-min garage power, base load, temperature) for the surrogate (Task B).
Usage: python run_v2.py [group ...]   (default: all groups)"""
import csv, json, os, sys, time, traceback
import numpy as np
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "results", "v2", "runs")
ALL = ["NOEV", "UNC", "TIMER", "TOU", "RAND", "VF", "TA", "HIST", "ML", "ORACLE"]


def jobs(groups):
    J = []
    cal = json.load(open(os.path.join(ROOT, "results", "v2", "feeder_calibration.json")))
    u0 = cal["garage_dt_peak_util"]
    if "main" in groups:
        for case, kw in (("MIX", {}), ("A", dict(n_li=0, charger="A")), ("B", dict(n_li=0, charger="B"))):
            for s in ALL:
                J.append(dict(name=f"main_{case}_{s}", kw=kw, strategy=s))
    if "N" in groups:
        for n in (5, 15, 20):
            for s in ("NOEV", "UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"N{n}_{s}", kw=dict(n=n, n_li=int(round(0.3 * n))), strategy=s))
    if "stress" in groups:
        for u in (0.8, 1.0):
            for s in ("NOEV", "UNC", "TOU", "VF", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"stress{int(u*100)}_{s}", kw=dict(other_scale=u / u0), strategy=s))
    if "highload" in groups:
        # mean feeder load from the Jul-Oct 2023 import (Table 33) instead of FY2022-23
        import params_v2 as PV
        f = (PV.v("E_import_Jul_Oct23") / 123 / 24) / (PV.v("E_import_FY23") / 8760)
        for s in ("NOEV", "UNC", "TOU", "TA", "ML", "ORACLE"):
            J.append(dict(name=f"highload_{s}", kw=dict(P_mean=cal["P_mean_load_kw"] * f), strategy=s, note=f"x{f:.3f}"))
    if "location" in groups:
        for loc in ("near", "mid"):
            for s in ("NOEV", "UNC", "TA", "ML"):
                J.append(dict(name=f"loc{loc}_{s}", kw=dict(garage_choice=loc), strategy=s))
    if "lv" in groups:
        for L in (50.0, 300.0):
            for s in ("NOEV", "UNC", "TA", "ML"):
                J.append(dict(name=f"lv{int(L)}_{s}", kw=dict(lv_len_m=L), strategy=s))
    if "phase" in groups:
        # phase allocation: all on phase 1 (worst case), and balanced by expected energy
        import garage_model as G
        veh = G.make_garage(0)
        e = np.array([v.energy_to_full(1 - v.mu_dod) for v in veh])
        order = np.argsort(-e); load = np.zeros(3); bal = np.zeros(10, int)
        for i in order:
            p = int(np.argmin(load)); bal[i] = p + 1; load[p] += e[i]
        for tag, ph in (("one", [1] * 10), ("bal", list(bal))):
            for s in ("NOEV", "UNC", "TA", "ML"):
                J.append(dict(name=f"phase{tag}_{s}", kw=dict(phases=ph), strategy=s))
    if "vsub" in groups:
        for s in ("NOEV", "UNC", "TA"):
            J.append(dict(name=f"vsub105_{s}", kw=dict(Vsub_pu=1.05), strategy=s))
    if "feeder" in groups:
        # 11 kV conductor (ACSR Wolf) and route length (+25 %) sensitivity; the customer load is unchanged
        for tag, kw in (("wolf", dict(mv_conductor="wolf")), ("route125", dict(route_factor=1.25))):
            for s in ("NOEV", "UNC", "TA"):
                J.append(dict(name=f"{tag}_{s}", kw=kw, strategy=s))
    if "pareto" in groups:
        for qE in (0.5, 0.9, 0.95, 0.98):
            for qD in (0.02, 0.05, 0.1, 0.25, 0.5):
                J.append(dict(name=f"pareto_ML_qE{qE}_qD{qD}", kw={}, strategy="ML", qE=qE, qD=qD))
        for qE in (0.5, 0.9, 0.98):
            for qD in (0.02, 0.1, 0.5):
                J.append(dict(name=f"pareto_HIST_qE{qE}_qD{qD}", kw={}, strategy="HIST", qE=qE, qD=qD))
        for dn in (30.0, 30.5, 31.5, 32.0):
            J.append(dict(name=f"pareto_TA_dep{dn}", kw={}, strategy="TA", dep_naive=dn))
    if "replicate" in groups:
        # ten further garages (never used for ML training: train 1-40, val 41-50, test 51-60)
        for g in range(201, 211):
            for s in ("NOEV", "UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"rep_g{g}_{s}", kw=dict(g=g), strategy=s))
    if "replicate2" in groups:
        for g in range(211, 226):
            for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"rep_g{g}_{s}", kw=dict(g=g), strategy=s))
    if "diverse" in groups:
        # garages of different size, chemistry mix and phase allocation
        for g in range(301, 313):
            rs = np.random.default_rng([11, g]); n = int(rs.integers(5, 21)); nli = int(rs.binomial(n, rs.uniform(0, 1)))
            ph = [int(x) for x in rs.integers(1, 4, n)]
            for s in ("UNC", "TA", "HIST", "ML"):
                J.append(dict(name=f"div_g{g}_{s}", kw=dict(g=g, n=n, n_li=nli, phases=ph), strategy=s))
    if "shift" in groups:
        from shift_cases import SHIFTS
        for tag, pv in SHIFTS.items():
            for g in range(401, 405):
                for s in ("UNC", "TA", "HIST", "ML", "MLDR"):
                    J.append(dict(name=f"shift_{tag}_g{g}_{s}", kw=dict(g=g), strategy=s, pv=pv))
    if "eff" in groups:
        # charger-A efficiency with the maximum of 0.80 reported for conventional easy-bike chargers (Salim 2016)
        for case, kw in (("MIX", {}), ("A", dict(n_li=0, charger="A"))):
            for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"eff80{case}_{s}", kw=kw, strategy=s, pv=dict(etaA_max=0.80)))
    if "ensemble" in groups:
        for i, kw in enumerate(json.load(open(os.path.join(ROOT, "data", "ensemble", "ensemble.json")))):
            for s in ("NOEV", "UNC", "ML"):
                J.append(dict(name=f"ens{i:02d}_{s}", kw=kw, strategy=s))
    if "feeders" in groups:
        for fid, kw in json.load(open(os.path.join(ROOT, "data", "feeders", "feeders.json"))).items():
            for s in ("NOEV", "UNC", "TA", "ML"):
                J.append(dict(name=f"fdr{fid}_{s}", kw=kw, strategy=s))
    if "taskB" in groups:
        rs = np.random.default_rng(7)
        for g in range(101, 121):
            s = ["UNC", "TIMER", "TOU", "RAND", "VF", "TA"][g % 6]
            ch = ["native", "A", "B"][g % 3]
            J.append(dict(name=f"taskB_g{g}_{s}_{ch}", kw=dict(g=g, charger=ch, n_li=0 if ch != "native" else 3,
                          other_scale=float(rs.uniform(1.0, 5.0))), strategy=s))
    return J


def work(job):
    os.makedirs(RUNS, exist_ok=True)
    out = os.path.join(RUNS, job["name"] + ".json")
    if os.path.exists(out):
        return job["name"], "cached"
    try:
        import params_v2 as PV
        # workers are reused: always reset, so that a TA plug-out case cannot affect later jobs
        if not hasattr(PV, "_dep_naive_default"):
            PV._dep_naive_default = PV.PAR["dep_naive"].value
        PV.PAR["dep_naive"].value = job.get("dep_naive", PV._dep_naive_default)
        # behaviour-shift overrides: restore every default first, then apply this job's own
        if not hasattr(PV, "_base"):
            PV._base = {k: p.value for k, p in PV.PAR.items()}
            PV._base["dep_naive"] = PV._dep_naive_default
        for k in [k for k in PV.PAR if k not in PV._base]:
            del PV.PAR[k]
        for k, val in PV._base.items():
            PV.PAR[k].value = val
        PV.PAR["dep_naive"].value = job.get("dep_naive", PV._dep_naive_default)
        for k, val in job.get("pv", {}).items():
            if k in PV.PAR:
                PV.PAR[k].value = val
            else:
                PV.add(k, val, "-", "Assumption")
        from evaluate_v2 import Evaluator, summarise
        t0 = time.time()
        ev = Evaluator(**job["kw"])
        fc = None
        if job["strategy"] in ("ML", "MLDR", "HIST"):
            from ml_forecast import forecasts_for, hist_forecasts_for
            kw = job["kw"]
            fn = hist_forecasts_for if job["strategy"] == "HIST" else forecasts_for
            fc = fn(g=kw.get("g", 0), n=kw.get("n"), n_li=kw.get("n_li"), qE=job.get("qE"), qD=job.get("qD"),
                    charger=kw.get("charger", "native"),
                    **(dict(models="taskA_models_DR.pkl") if job["strategy"] == "MLDR" else {}))
        rec, prof = ev.run("ML" if job["strategy"] == "MLDR" else job["strategy"], forecast=fc)
        days = list(range(len(rec)))
        pq = ev.pq_year(prof, days) if job["strategy"] != "NOEV" else {}
        s = summarise(rec, pq)
        s.update(name=job["name"], strategy=job["strategy"], kw={k: (list(map(int, v)) if k == "phases" else v)
                                                              for k, v in job["kw"].items()},
                 runtime_s=time.time() - t0, n_veh=ev.n, garage_dt=ev.F.dts[ev.F.ig]["name"],
                 n_A=sum(v.charger == "A" for v in ev.veh), n_B=sum(v.charger == "B" for v in ev.veh),
                 other_scale=ev.other_scale, P_mean=ev.P_mean, qE=job.get("qE"), qD=job.get("qD"), dep_naive=job.get("dep_naive"))
        with open(os.path.join(RUNS, job["name"] + "_days.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, list(rec[0])); w.writeheader(); w.writerows(rec)
        if not job["name"].startswith(("ens", "fdr", "shift", "div")):
            np.savez_compressed(os.path.join(RUNS, job["name"] + "_prof.npz"),
                            Pg=np.stack([p["Pg"] for p in prof]), base=np.stack([p["base"] for p in prof]),
                            th=np.stack([p["th"] for p in prof]))
        json.dump(s, open(out, "w"), indent=1, default=float)
        return job["name"], "%.0f s" % (time.time() - t0)
    except Exception:
        return job["name"], "FAILED\n" + traceback.format_exc()


if __name__ == "__main__":
    groups = sys.argv[1:] or ["main", "N", "stress", "highload", "location", "lv", "phase", "vsub", "feeder", "pareto", "taskB", "replicate",
                              "replicate2", "diverse", "shift", "eff", "ensemble", "feeders"]
    J = jobs(groups)
    print(len(J), "jobs", flush=True)
    t0 = time.time()
    with Pool(processes=int(os.environ.get("NPROC", 12))) as P:
        for name, st in P.imap_unordered(work, J):
            print(f"[{time.time()-t0:6.0f}s] {name}: {st}", flush=True)
