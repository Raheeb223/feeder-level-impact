"""Experiment runner (v2): every case x strategy is a year-long run (365 windows) of evaluate_v2.
Runs are independent and executed in parallel processes. Each run writes
results/v2/runs/<name>.json (annual summary) and <name>_days.csv (daily records), plus
<name>_prof.npz (15-min garage power, base load, temperature) for the surrogate (Task B).
Usage: python run_v2.py [group ...]   (default: all groups)"""
import csv, json, os, sys, time, traceback
import numpy as np
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.environ.get("RUNS_DIR", os.path.join(ROOT, "results", "v2", "runs"))
LPM0 = os.environ.get("LP_M", "1e4")                    # unserved-energy penalty for jobs without their own (README: LP_M=1e3 check)
ALL = ["NOEV", "UNC", "TIMER", "TOU", "RAND", "VF", "TA", "HIST", "ML", "ORACLE"]


def jobs(groups):
    J = []
    cal = json.load(open(os.path.join(ROOT, "results", "v2", "feeder_calibration.json")))
    u0 = cal["garage_dt_peak_util"]
    if "main" in groups:
        for case, kw in (("MIX", {}), ("A", dict(n_li=0, charger="A")), ("B", dict(n_li=0, charger="B"))):
            for s in ALL:
                J.append(dict(name=f"main_{case}_{s}", kw=kw, strategy=s))
    if "dtbus" in groups:
        # revision: IEEE 519 with the PCC at the DT LV bus (pq_dtbus); same runs as "main", fewer strategies
        for case, kw in (("MIX", {}), ("A", dict(n_li=0, charger="A")), ("B", dict(n_li=0, charger="B"))):
            for s in ("UNC", "TOU", "TA", "ML"):
                J.append(dict(name=f"dtbus_{case}_{s}", kw=kw, strategy=s))
    if "approx" in groups:
        # revision: LP approximations - 28 instead of 14 tangents, and planners that know tonight's other load
        # instead of the load one week earlier; case-study garage and five replicates
        for g in [0, 201, 202, 203, 204, 205]:
            for s in ("TA", "ML"):
                J.append(dict(name=f"apx_tan28_g{g}_{s}", kw=dict(g=g), strategy=s, pv=dict(n_tangent=28)))
                J.append(dict(name=f"apx_bgp_g{g}_{s}", kw=dict(g=g), strategy=s, pv=dict(bg_perfect=1)))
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
    # ---------------- revision runs (results/v2/runs_r2) ----------------
    if "r2main" in groups:
        for s in ALL[1:]:
            J.append(dict(name=f"main_MIX_{s}", kw={}, strategy=s))
        for case, kw in (("A", dict(n_li=0, charger="A")), ("B", dict(n_li=0, charger="B"))):
            for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"main_{case}_{s}", kw=kw, strategy=s))
    if "r2rep" in groups:
        for g in range(201, 226):
            for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"rep_g{g}_{s}", kw=dict(g=g), strategy=s))
    if "val" in groups:
        # tuning of every planner on the validation garages 41-50 (same grid size for HIST and ML)
        for g in range(41, 51):
            J.append(dict(name=f"val_g{g}_UNC", kw=dict(g=g), strategy="UNC"))
            for dn in (28.0, 28.5, 29.0, 29.5, 30.0, 30.5, 31.0, 31.5, 32.0):
                J.append(dict(name=f"val_g{g}_TA_dep{dn}", kw=dict(g=g), strategy="TA", dep_naive=dn))
            for st in ("HIST", "ML"):
                # HIST can use any quantile; ML is limited to the quantile models trained (0.02 <= q <= 0.98)
                for qE in ((0.5, 0.9, 0.98, 0.99) if st == "HIST" else (0.5, 0.9, 0.98)):
                    for qD in ((0.005, 0.02, 0.1, 0.5) if st == "HIST" else (0.02, 0.1, 0.5)):
                        J.append(dict(name=f"val_g{g}_{st}_qE{qE}_qD{qD}", kw=dict(g=g), strategy=st, qE=qE, qD=qD))
    if "hdiv" in groups:
        # phase-angle diversity between diode-bridge chargers: designs drawn from the 300-design sweep
        for case, kw in (("MIX", {}), ("A", dict(n_li=0, charger="A"))):
            for sd in range(1, 6):
                for s in ("UNC", "TA", "ML"):
                    J.append(dict(name=f"hdiv{sd}_{case}_{s}", kw=kw, strategy=s, hdiv=sd))
                    J.append(dict(name=f"hdivang{sd}_{case}_{s}", kw=kw, strategy=s, hdiv=sd, hdiv_angle=True))
    if "online" in groups:
        # forecasts from the run's own history: true energy (MLO), metered energy + cut-off flag (MLM, HISTM)
        for g in [0] + list(range(201, 226)):
            for s in ("MLO", "MLM", "HISTM"):
                J.append(dict(name=f"onl_g{g}_{s}", kw=dict(g=g), strategy=s))
    if "tuned" in groups:
        # settings chosen on the validation garages (analyse_r2.py tune), evaluated on the case-study garage and
        # the replicates; a setting chosen by both rules is run once
        T_ = json.load(open(os.path.join(ROOT, "results", "v2", "tuning_choice.json")))
        uniq = {}
        for rule, ch in T_.items():
            for st, par in ch.items():
                uniq[(st, json.dumps(par, sort_keys=True))] = par
        for (st, key), par in sorted(uniq.items()):
            tag = "_".join(f"{k}{v}" for k, v in sorted(par.items()))
            for g in [0] + list(range(201, 226)):
                J.append(dict(name=f"tun_g{g}_{st}_{tag}", kw=dict(g=g), strategy=st, **par))
    # ---------------- revision 3 runs (RUNS_DIR=results/v2/runs_r3) ----------------
    G3 = [0] + list(range(201, 226))
    if "r3base" in groups:
        # further forecast baselines and the neutral-aware objective, case-study garage and replicates
        for g in G3:
            for s in ("RATIO", "EWMA", "LRP", "MLA"):
                J.append(dict(name=f"r3_g{g}_{s}", kw=dict(g=g), strategy=s))
            J.append(dict(name=f"r3_g{g}_MLN", kw=dict(g=g), strategy="MLN", pv=dict(obj_A_weight=1.0)))
    if "r3allA" in groups:
        # replicate garages with ten lead-acid packs on diode-bridge chargers (the field-typical garage)
        for g in G3:
            for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE", "RATIO", "MLN"):
                J.append(dict(name=f"r3A_g{g}_{s}", kw=dict(g=g, n_li=0, charger="A"), strategy=s,
                              **(dict(pv=dict(obj_A_weight=1.0)) if s == "MLN" else {})))
    if "r3big" in groups:
        for n in (40, 60):
            for s in ("NOEV", "UNC", "TOU", "TA", "HIST", "ML", "ORACLE", "RATIO"):
                J.append(dict(name=f"r3N{n}_{s}", kw=dict(n=n, n_li=int(round(0.3 * n))), strategy=s))
            for s in ("NOEV", "UNC", "TOU", "TA", "ML", "MLN"):
                J.append(dict(name=f"r3N{n}A_{s}", kw=dict(n=n, n_li=0, charger="A"), strategy=s,
                              **(dict(pv=dict(obj_A_weight=1.0)) if s == "MLN" else {})))
    if "r3stress" in groups:
        cal3 = u0
        J.append(dict(name="r3s100_NOEV", kw=dict(other_scale=1.0 / cal3), strategy="NOEV"))
        for g in [0] + list(range(201, 211)):
            for s in ("UNC", "TA", "HIST", "ML", "RATIO"):
                J.append(dict(name=f"r3s100_g{g}_{s}", kw=dict(g=g, other_scale=1.0 / cal3), strategy=s))
            J.append(dict(name=f"r3s100A_g{g}_UNC", kw=dict(g=g, n_li=0, charger="A", other_scale=1.0 / cal3), strategy="UNC"))
            J.append(dict(name=f"r3s100A_g{g}_ML", kw=dict(g=g, n_li=0, charger="A", other_scale=1.0 / cal3), strategy="ML"))
    if "r3pq" in groups:
        for case, kw in (("MIX", {}), ("A", dict(n_li=0, charger="A")), ("B", dict(n_li=0, charger="B"))):
            for s in ("UNC", "TOU", "TA", "ML", "MLN"):
                J.append(dict(name=f"r3pq_{case}_{s}", kw=kw, strategy=s, **(dict(pv=dict(obj_A_weight=1.0)) if s == "MLN" else {})))
        for case, kw in (("MIX", {}), ("A", dict(n_li=0, charger="A"))):
            for sd in range(1, 6):
                for s in ("UNC", "TA", "ML"):
                    J.append(dict(name=f"r3hdiv{sd}_{case}_{s}", kw=kw, strategy=s, hdiv=sd))
    if "r3voll" in groups:
        # finite value of lost load: penalty M per kWh below the largest marginal value of the squares
        for g in [0] + list(range(201, 211)):
            for M_ in (3, 10, 30):
                for s in ("TA", "ML"):
                    J.append(dict(name=f"r3M{M_}_g{g}_{s}", kw=dict(g=g), strategy=s, lpm=M_))
    if "r3eta" in groups:
        for eb in (0.60, 0.85):
            for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
                J.append(dict(name=f"r3eta{int(eb*100)}_{s}", kw={}, strategy=s, pv=dict(etaBat_LA=eb)))
    if "r3tau" in groups:
        for tag, tt in (("lo", (2.0, 2 / 60)), ("hi", (4.0, 10 / 60))):
            for st, kw in (("m", {}), ("s", dict(other_scale=1.0 / u0))):
                for s in ("NOEV", "UNC", "ML"):
                    J.append(dict(name=f"r3tau{tag}{st}_{s}", kw=kw, strategy=s, pv=dict(dt_tauTO_h=tt[0], dt_tauW_h=tt[1])))
    if "r3pool" in groups:
        # garage pool of the many-garage study with per-phase profiles; MLF: feeder-level signal (59 garages)
        for g in G3:
            for s in ("UNC", "TOU", "ML", "MLF"):
                J.append(dict(name=f"r3pool_g{g}_{s}", kw=dict(g=g), strategy=s,
                              **(dict(pv=dict(fsig_K=59.0)) if s == "MLF" else {})))
    if "r3valR" in groups:
        # tuning of the ratio planner on the validation garages, same grid and rules as the statistical planner
        for g in range(41, 51):
            for qE in (0.5, 0.9, 0.98, 0.99):
                for qD in (0.005, 0.02, 0.1, 0.5):
                    J.append(dict(name=f"val_g{g}_RATIO_qE{qE}_qD{qD}", kw=dict(g=g), strategy="RATIO", qE=qE, qD=qD))
    if "r3tunR" in groups:
        T_ = json.load(open(os.path.join(ROOT, "results", "v2", "tuning_choice_r3.json")))
        uniq = {json.dumps(T_[r]["RATIO"], sort_keys=True): T_[r]["RATIO"] for r in T_}
        for par in uniq.values():
            tag = "_".join(f"{k}{v}" for k, v in sorted(par.items()))
            for g in G3:
                J.append(dict(name=f"tun_g{g}_RATIO_{tag}", kw=dict(g=g), strategy="RATIO", **par))
    if "r3shift" in groups:
        from shift_cases import SHIFTS
        for tag, pv in SHIFTS.items():
            for g in range(401, 417):
                for s in ("UNC", "TA", "HIST", "ML", "MLDR", "RATIO", "MLA"):
                    J.append(dict(name=f"r3sh_{tag}_g{g}_{s}", kw=dict(g=g), strategy=s, pv=pv))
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
        os.environ["LP_M"] = str(job.get("lpm", LPM0))         # (revision 3) finite value of lost load; default from the environment
        for k, val in job.get("pv", {}).items():
            if k in PV.PAR:
                PV.PAR[k].value = val
            else:
                PV.add(k, val, "-", "Assumption")
        from evaluate_v2 import Evaluator, summarise
        t0 = time.time()
        ev = Evaluator(**job["kw"])
        if job.get("hdiv"):
            ev.set_harmonic_diversity(job["hdiv"], angle_only=job.get("hdiv_angle", False))
        fc = None; onl = None
        if job["strategy"] in ("MLO", "MLM", "HISTM"):
            from ml_online import Online
            onl = Online(ev, "meter" if job["strategy"] != "MLO" else "oracle", qE=job.get("qE"), qD=job.get("qD"),
                         kind="HIST" if job["strategy"] == "HISTM" else "ML")
            fc = onl.new_forecast(ev.nd)
        elif job["strategy"] in ("RATIO", "EWMA", "LRP", "MLA"):
            from ml_baselines import forecasts
            kw = job["kw"]
            fc = forecasts(job["strategy"], g=kw.get("g", 0), n=kw.get("n"), n_li=kw.get("n_li"), qE=job.get("qE"),
                           qD=job.get("qD"), charger=kw.get("charger", "native"))
        elif job["strategy"] in ("ML", "MLDR", "HIST", "MLN", "MLF"):
            from ml_forecast import forecasts_for, hist_forecasts_for
            kw = job["kw"]
            fn = hist_forecasts_for if job["strategy"] == "HIST" else forecasts_for
            fc = fn(g=kw.get("g", 0), n=kw.get("n"), n_li=kw.get("n_li"), qE=job.get("qE"), qD=job.get("qD"),
                    charger=kw.get("charger", "native"),
                    **(dict(models="taskA_models_DR.pkl") if job["strategy"] == "MLDR" else {}))
        smap = {"MLDR": "ML", "MLO": "ML", "MLM": "ML", "HISTM": "HIST", "RATIO": "ML", "EWMA": "ML", "LRP": "ML",
                "MLA": "ML", "MLN": "ML", "MLF": "ML"}
        rec, prof = ev.run(smap.get(job["strategy"], job["strategy"]), forecast=fc, online=onl)
        days = list(range(len(rec)))
        pq = ev.pq_year(prof, days) if job["strategy"] != "NOEV" else {}
        s = summarise(rec, pq)
        s.update(name=job["name"], strategy=job["strategy"], kw={k: (list(map(int, v)) if k == "phases" else v)
                                                              for k, v in job["kw"].items()},
                 runtime_s=time.time() - t0, n_veh=ev.n, garage_dt=ev.F.dts[ev.F.ig]["name"],
                 n_A=sum(v.charger == "A" for v in ev.veh), n_B=sum(v.charger == "B" for v in ev.veh),
                 other_scale=ev.other_scale, P_mean=ev.P_mean, qE=job.get("qE"), qD=job.get("qD"), dep_naive=job.get("dep_naive"),
                 hdiv=job.get("hdiv"), hdiv_angle=job.get("hdiv_angle"), hdiv_designs=getattr(ev, "hdiv", None))
        with open(os.path.join(RUNS, job["name"] + "_days.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, list(rec[0])); w.writeheader(); w.writerows(rec)
        if job["name"].startswith(("r3pool", "r3pq")):
            np.savez_compressed(os.path.join(RUNS, job["name"] + "_prof.npz"), Pg=np.stack([p["Pg"] for p in prof]),
                                Pph=np.stack([p["Pph"] for p in prof]), Inn=np.stack([p["Inn"] for p in prof]))
        elif job["name"].startswith("r3"):
            pass
        elif not job["name"].startswith(("ens", "fdr", "shift", "div", "val", "hdiv", "onl", "tun")):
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
