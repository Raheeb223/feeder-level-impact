"""Generate paper/numbers_v2.tex (\\Wv... macros) and paper/tab_vehicles.tex from the v2 result files.

Every number in the v2 manuscript is produced here from results/v2/* or data/*; nothing is typed by
hand. Re-run after any change of the simulations:  python macros_v2.py
"""
import csv
import glob
import json
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda *p: os.path.join(ROOT, *p)
M = {}
os.makedirs(R("paper"), exist_ok=True)


def put(name, val, fmt="{:.1f}"):
    M[name] = fmt.format(val) if not isinstance(val, str) else val


def jload(*p):
    return json.load(open(R(*p)))


# ---------------------------------------------------------------- GIS and feeder
rs = jload("data", "feeder", "reconstruction_summary.json")
cal = jload("results", "v2", "feeder_calibration.json")
pcc = jload("results", "v2", "garage_pcc.json")
par = pd.read_csv(R("results", "v2", "parameters.csv")).set_index("key")
pv = lambda k: float(par.loc[k, "value"])

dl = open(R("data", "raw_dpdc", "download_log.txt")).readline().split()[0]
put("WvDownloadDate", dl)
dt = jload("data", "raw_dpdc", "dt.json")["features"]
dta = [f.get("attributes", f) for f in dt]
put("WvGISnDT", "{:,}".format(len(dta)).replace(",", "\\,"))
put("WvGISnFeeders", str(rs["n_feeders_gis"]))
pole = jload("data", "raw_dpdc", "pole.json")["features"]
pa = [f.get("attributes", f) for f in pole]
put("WvGISnPoles", "{:,}".format(len(pa)).replace(",", "\\,"))
put("WvGISfromPole", "{:,}".format(sum(1 for a in pa if str(a.get("FromPoleID") or "").strip())).replace(",", "\\,"))
def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None
pl = [_f(a.get("PercentageLoading")) for a in dta]
put("WvGISloadingPlaceholder", 100 * sum(1 for x in pl if x is not None and abs(x - 2.75) < 1e-9) / len(pl), "{:.1f}")
kva_gis = sum(_f(a["CapacityinKVA"]) or 0 for a in dta)
put("WvDPDCutil", 100 * 2135e3 / (0.9 * kva_gis), "{:.0f}")

put("WvNcand", str(rs["n_candidates"]))
put("WvFeedNDT", str(rs["nDT"]))
put("WvFeedMVA", rs["kVA"] / 1000, "{:.1f}")
dts = pd.read_csv(R("data", "feeder", "dts.csv"))
put("WvFeedNtwo", str(int(dts.kVA.isin([200, 250]).sum())))
put("WvEimport", pv("E_import_FY23") / 1e6, "{:.2f}")
put("WvEsold", pv("E_sold_FY23") / 1e6, "{:.2f}")
put("WvLossPub", cal["total_loss_pub_pct"], "{:.2f}")
put("WvFeedPoles", "{:,}".format(rs["poles_gis"]).replace(",", "\\,"))
put("WvBuses", str(rs["buses"]))
put("WvLines", str(rs["lines"]))
put("WvRouteKm", rs["route_length_km"], "{:.1f}")
put("WvSpanMed", rs["span_median_m"], "{:.0f}")
put("WvSpanPninetyfive", rs["span_p95_m"], "{:.0f}")
put("WvFirstSpan", rs["first_span_m"], "{:.0f}")
put("WvCableShare", 100 * rs["cable_share_route"], "{:.1f}")
put("WvDTr", pcc["dt_Rpct"], "{:.2f}")
put("WvDTx", pcc["dt_Xpct"], "{:.2f}")
put("WvSscBus", cal["Ssc11_MVA"], "{:.0f}")
put("WvPmean", cal["P_mean_load_kw"], "{:.0f}")
put("WvPpeak", cal["P_head_peak_kw"], "{:.0f}")
put("WvIpeak", cal["peak_current_A"], "{:.0f}")
put("WvIpeakPct", 100 * cal["peak_current_A"] / pv("dog_amp"), "{:.0f}")
put("WvLF", cal["load_factor"], "{:.2f}")
put("WvTechLoss", cal["tech_loss_pct"], "{:.2f}")
put("WvDTutil", 100 * cal["dt_peak_util_feeder"], "{:.0f}")
hl = (pv("E_import_Jul_Oct23") / 123 / 24) / (pv("E_import_FY23") / 8760)
put("WvHighLoadFactor", hl, "{:.2f}")
put("WvNparams", str(len(par)))

# ---------------------------------------------------------------- garage connection
put("WvGarDist", pcc["dist_m"] / 1000, "{:.1f}")
put("WvGarShare", 100 * pcc["dt_kVA"] / rs["kVA"], "{:.2f}")
unb = [float(x) for x in str(par.loc["lv_unbalance", "value"]).strip("()[] ").split(",")]
put("WvUnbA", 100 * unb[0], "{:.0f}"); put("WvUnbB", 100 * unb[1], "{:.0f}"); put("WvUnbC", 100 * unb[2], "{:.0f}")
put("WvLVlen", pcc["lv_len_m"], "{:.0f}")
put("WvSscHV", pcc["Ssc_hv_MVA"], "{:.1f}")
put("WvXRHV", pcc["XR_hv"], "{:.2f}")
put("WvIsc", pcc["Isc_pcc_A"], "{:.0f}")
put("WvPbaseNight", pcc["Pbase_night_kW"], "{:.1f}")
put("WvVhvNight", pcc["Vhv_night_pu"], "{:.3f}")
put("WvVgarNight", pcc["Vgar_night_V"], "{:.0f}")

# ---------------------------------------------------------------- Simscape
tp = pd.read_csv(R("results", "v2", "pq_taper_v2.csv"))
pb215 = float(np.interp(2.15, tp.Ecell_V, tp.Pbattery_W))
put("WvBoost", 100 * (pb215 / 900 - 1), "{:.0f}")
cl = pd.read_csv(R("results", "v2", "pq_v2_clusters.csv")).set_index("Case")
put("WvDPFA", cl.loc["A_N10", "DPF"], "{:.3f}")
put("WvDPFB", cl.loc["B_N10", "DPF"], "{:.3f}")
put("WvEtaB", cl.loc["B_N10", "Efficiency"], "{:.3f}")
for c, tag in (("MIX_N10", "Mix"), ("A_N10", "A"), ("B_N10", "B"), ("A_N20", "Atwenty"), ("B_N20", "Btwenty"), ("A_N5", "Afive")):
    put(f"WvSl{tag}THDi", cl.loc[c, "THDi_pct"], "{:.1f}")
    put(f"WvSl{tag}PF", cl.loc[c, "PF"], "{:.3f}")
    put(f"WvSl{tag}THDv", cl.loc[c, "THDv_pct"], "{:.2f}")
    put(f"WvSl{tag}In", cl.loc[c, "Ineutral_A"], "{:.1f}")
    put(f"WvSl{tag}InRatio", cl.loc[c, "In_over_Iphase"], "{:.2f}")
    put(f"WvSl{tag}Ithree", cl.loc[c, "I3_pct"], "{:.1f}")
    put(f"WvSl{tag}THDiDT", cl.loc[c, "THDi_transformer_pct"], "{:.1f}")
    put(f"WvSl{tag}Triplen", 100 * cl.loc[c, "Neutral_triplen_share"], "{:.0f}")
iec = pd.read_csv(R("results", "v2", "pq_v2_iec.csv"))
for case, tag in (("A_N10", "A"), ("B_N10", "B"), ("MIX_N10", "Mix")):
    q = iec[iec.Case == case]
    put(f"WvIEC{tag}n", str(len(q)))
    put(f"WvIEC{tag}fail", str(int((q.ClassA_compliant == 0).sum())))
    put(f"WvIEC{tag}worst", q.WorstRatio.max(), "{:.2f}")
sp = pd.read_csv(R("results", "v2", "superposition_check.csv"), dtype={"phase": str})
sp = sp[sp.h > 1]
err = sp.groupby(["case", "phase"])[["simscape_A", "superposition_A"]].apply(
    lambda x: 100 * (np.sqrt((x.superposition_A ** 2).sum()) / np.sqrt((x.simscape_A ** 2).sum()) - 1))
put("WvSupA", err["A_N10"].mean(), "{:.1f}")
put("WvSupAmin", err["A_N10"].min(), "{:.1f}")
put("WvSupAmax", err["A_N10"].max(), "{:.1f}")
put("WvSupB", err["B_N10"].mean(), "{:.1f}")
put("WvSupAtwenty", err["A_N20"].mean(), "{:.1f}")
put("WvSupMix", err["MIX_N10"].mean(), "{:.1f}")

# ---------------------------------------------------------------- thermal, optimisation
put("WvRloss", 2860 / 480, "{:.2f}")
put("WvAgeRefFactor", np.exp(15000 / (95 + 273) - 15000 / (110 + 273)), "{:.1f}")
put("WvBeta", 15000 / 383 ** 2, "{:.3f}")
th = jload("results", "v2", "thermal_port_check.json")
e = th["max_abs_thH_K"]
ex = int(np.floor(np.log10(e)))
put("WvThermPortErr", "${:.0f}\\times10^{{{}}}$".format(e / 10 ** ex, ex))

# ---------------------------------------------------------------- ML Task A
em = pd.read_csv(R("results", "v2", "ml", "taskA_energy_metrics.csv"))
ntr = em[em.split == "val"].n.iloc[0] * 4  # 40 training garages vs 10 validation garages
put("WvMLnTrain", "{:,}".format(int(ntr)).replace(",", "\\,"))
put("WvMLnTest", "{:,}".format(int(em[em.split == "test"].n.iloc[0])).replace(",", "\\,"))
mk = {"Persistence": "Pers", "Mean-7": "Mean", "Physics (nameplate)": "Phys", "Linear regression": "LR",
      "Random forest": "RF", "SVR (RBF)": "SVR", "MLP": "MLP", "XGBoost": "XGB", "PI-XGBoost": "PI"}
for _, r in em[em.split.isin(["test", "deploy"])].iterrows():
    s = "T" if r.split == "test" else "D"
    t = mk[r.model]
    put(f"WvA{s}{t}MAE", r.MAE, "{:.3f}")
    put(f"WvA{s}{t}Rtwo", r.R2, "{:.3f}")
    put(f"WvA{s}{t}MAPE", r.MAPE, "{:.1f}")
    put(f"WvA{s}{t}MAEext", r.MAE_ext, "{:.3f}")
    put(f"WvA{s}{t}MAElow", r.MAE_lowSOH, "{:.3f}")
    put(f"WvA{s}{t}Fit", r.fit_s, "{:.1f}")
    put(f"WvA{s}{t}Inf", r.infer_us, "{:.1f}")

T_ = em[em.split == "test"].set_index("model")
mlm = ["Random forest", "MLP", "XGBoost", "PI-XGBoost"]
put("WvAMLRtwoMin", T_.loc[mlm, "R2"].min(), "{:.3f}"); put("WvAMLRtwoMax", T_.loc[mlm, "R2"].max(), "{:.3f}")
put("WvAMLMAEMin", T_.loc[mlm, "MAE"].min(), "{:.3f}"); put("WvAMLMAEMax", T_.loc[mlm, "MAE"].max(), "{:.3f}")
put("WvAMLSpread", 100 * (T_.loc[mlm, "MAE"].max() / T_.loc[mlm, "MAE"].min() - 1), "{:.0f}")
put("WvARedPhys", 100 * (1 - T_.loc["PI-XGBoost", "MAE"] / T_.loc["Physics (nameplate)", "MAE"]), "{:.0f}")
put("WvARedMean", 100 * (1 - T_.loc["PI-XGBoost", "MAE"] / T_.loc["Mean-7", "MAE"]), "{:.0f}")
put("WvASVRslow", "{:,.0f}".format(T_.loc["SVR (RBF)", "infer_us"] / T_.loc["XGBoost", "infer_us"]).replace(",", "\\,"))
dm = pd.read_csv(R("results", "v2", "ml", "taskA_departure_metrics.csv"))
for _, r in dm[dm.split == "test"].iterrows():
    t = {"Fixed 07:00": "Fixed", "Persistence": "Pers", "Mean-7": "Mean", "XGBoost": "XGB"}[r.model]
    put(f"WvDep{t}MAE", 60 * r.MAE, "{:.0f}")      # minutes
    put(f"WvDep{t}Rtwo", r.R2, "{:.2f}")
qc = pd.read_csv(R("results", "v2", "ml", "taskA_quantile_calibration.csv"))
for _, r in qc[qc.split == "test"].iterrows():
    put("WvCov%s%s" % (r.target, {0.02: "two", 0.05: "five", 0.1: "ten", 0.25: "twentyfive", 0.5: "fifty", 0.9: "ninety",
                                   0.95: "ninetyfive", 0.98: "ninetyeight"}[round(r.alpha, 2)]), 100 * r.coverage, "{:.1f}")

# ---------------------------------------------------------------- year-long runs (if present)
runs = {os.path.basename(p)[:-5]: json.load(open(p)) for p in glob.glob(R("results", "v2", "runs", "*.json"))}
json.dump(sorted(runs), open(R("results", "v2", "runs_index.json"), "w"))

put("WvVmvMinYear", cal["Vmv_min_year"], "{:.3f}")
put("WvEtaA", cl.loc["A_N10", "Efficiency"], "{:.3f}")
# thermal periodic state: the initial-condition error decays by exp(-24 h / tau_TO) per repeated night
res = np.exp(-2 * 24 / pv("dt_tauTO_h"))
ex = int(np.floor(np.log10(res)))
put("WvThermResid", "${:.0f}\\times10^{{{}}}$".format(res / 10 ** ex, ex))
if runs:
    rt = [r["runtime_s"] for r in runs.values() if "runtime_s" in r]
    put("WvRunMinS", min(rt), "{:.0f}")
    put("WvRunMaxMin", max(rt) / 60, "{:.0f}")

# ---------------------------------------------------------------- per-run results: \res{run}{metric}
FMT = dict(unserved_kWh="{:.1f}", unserved_pct="{:.2f}", nights_unserved="{:.0f}", Pg_peak_kW="{:.1f}",
           Vgar_min_pu="{:.3f}", Vgar_p1_pu="{:.3f}", VUF_max_pct="{:.2f}", VUF_p95_pct="{:.2f}",
           Vmv_min_pu="{:.4f}", Sdt_max_pu="{:.3f}", In_lv_max_A="{:.1f}", In_dt_max_A="{:.1f}",
           Ploss_MWh="{:.2f}", Plv_loss_kWh="{:.1f}", thH_max_C="{:.1f}", ageing_h_per_yr="{:.2f}",
           THDv_max_pct="{:.2f}", THDv_dt_max_pct="{:.2f}", FHL_max="{:.2f}", IL_A="{:.1f}", IscIL="{:.0f}",
           TDD_week_p95_max="{:.1f}", TDD_week_p99_max="{:.1f}", I3_week_p95_max="{:.1f}", TDD_lim="{:.0f}",
           I3_lim="{:.0f}", E_need_MWh="{:.2f}", runtime_s="{:.0f}")
RES = {}


def noev_of(name):
    if name.startswith("eff80"):
        return "main_" + name[5:].rsplit("_", 1)[0] + "_NOEV"
    if name.startswith("pareto_"):
        return "main_MIX_NOEV"
    return name.rsplit("_", 1)[0] + "_NOEV"


for name, r in runs.items():
    for k, f_ in FMT.items():
        if k in r and r[k] is not None:
            RES[(name, k)] = f_.format(r[k])
    RES[(name, "Sdtpct")] = "{:.1f}".format(100 * r["Sdt_max_pu"])
    base = runs.get(noev_of(name))
    if base and r["strategy"] != "NOEV":
        RES[(name, "dLosskWh")] = "{:.0f}".format(1000 * (r["Ploss_MWh"] - base["Ploss_MWh"]))
        RES[(name, "dLossPct")] = "{:.2f}".format(100 * (r["Ploss_MWh"] - base["Ploss_MWh"]) / base["Ploss_MWh"])
        RES[(name, "dLVlosskWh")] = "{:.1f}".format(r["Plv_loss_kWh"] - base["Plv_loss_kWh"])
        RES[(name, "dAgeing")] = "{:.2f}".format(r["ageing_h_per_yr"] - base["ageing_h_per_yr"])
        RES[(name, "dAgeingPct")] = "{:.0f}".format(100 * (r["ageing_h_per_yr"] / base["ageing_h_per_yr"] - 1))
        RES[(name, "dVmv")] = "{:.4f}".format(base["Vmv_min_pu"] - r["Vmv_min_pu"])
        RES[(name, "dVmvV")] = "{:.1f}".format(11000 * (base["Vmv_min_pu"] - r["Vmv_min_pu"]))
        RES[(name, "dVmvPct")] = "{:.2f}".format(100 * (base["Vmv_min_pu"] - r["Vmv_min_pu"]))
        RES[(name, "dthH")] = "{:.2f}".format(r["thH_max_C"] - base["thH_max_C"])
        RES[(name, "dSdtPct")] = "{:.1f}".format(100 * (r["Sdt_max_pu"] - base["Sdt_max_pu"]))
        RES[(name, "dVgarPct")] = "{:.2f}".format(100 * (base["Vgar_min_pu"] - r["Vgar_min_pu"]))
        if r.get("TDD_lim"):
            RES[(name, "TDDratio")] = "{:.1f}".format(r["TDD_week_p95_max"] / r["TDD_lim"])
    unc = runs.get(name.rsplit("_", 1)[0] + "_UNC")
    if unc and r["strategy"] not in ("NOEV", "UNC") and base:
        for k, tag in (("Sdt_max_pu", "Sdt"), ("In_lv_max_A", "In"), ("VUF_max_pct", "VUF"), ("Pg_peak_kW", "Pg")):
            RES[(name, "red" + tag)] = "{:.0f}".format(100 * (1 - r[k] / unc[k]))
        ea, eu = r["ageing_h_per_yr"] - base["ageing_h_per_yr"], unc["ageing_h_per_yr"] - base["ageing_h_per_yr"]
        if eu > 0:
            RES[(name, "redAgeing")] = "{:.0f}".format(100 * (1 - ea / eu))
        RES[(name, "dUnsUNC")] = "{:.0f}".format(r["unserved_kWh"] - unc["unserved_kWh"])
        RES[(name, "dUnsPctUNC")] = "{:.2f}".format(r["unserved_pct"] - unc["unserved_pct"])
        for q in ("TA", "HIST"):
            o = runs.get(name.rsplit("_", 1)[0] + "_" + q)
            if o and o["unserved_kWh"] > 0:
                RES[(name, "cutUns" + q)] = "{:.0f}".format(100 * (1 - r["unserved_kWh"] / o["unserved_kWh"]))
        if unc["unserved_kWh"] > 0:
            RES[(name, "unsXUNC")] = "{:.0f}".format(r["unserved_kWh"] / unc["unserved_kWh"])
        RES[(name, "redLVloss")] = "{:.0f}".format(100 * (1 - r["Plv_loss_kWh"] / unc["Plv_loss_kWh"]))
        la, lu = r["Ploss_MWh"] - base["Ploss_MWh"], unc["Ploss_MWh"] - base["Ploss_MWh"]
        if lu > 0:
            RES[(name, "redLoss")] = "{:.0f}".format(100 * (1 - la / lu))
        vd, vu = base["Vgar_min_pu"] - r["Vgar_min_pu"], base["Vgar_min_pu"] - unc["Vgar_min_pu"]
        if vu > 0:
            RES[(name, "redVdrop")] = "{:.0f}".format(100 * (1 - vd / vu))

SHORT_S = {"UNC": "UNC", "TA": "TA", "ML": "ML"}
# replicate garages
rep = {}
for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
    rep[s] = [runs.get(f"rep_g{g}_{s}") for g in range(201, 226)]
if all(rep["ML"]) and all(rep["UNC"]):
    red = [100 * (1 - m["In_lv_max_A"] / u["In_lv_max_A"]) for m, u in zip(rep["ML"], rep["UNC"])]
    put("WvRepMLInMean", np.mean(red), "{:.0f}"); put("WvRepMLInMin", min(red), "{:.0f}"); put("WvRepMLInMax", max(red), "{:.0f}")
    for s in rep:
        if all(rep[s]):
            put(f"WvRep{s}Uns", np.mean([r["unserved_kWh"] for r in rep[s]]), "{:.0f}")
    put("WvRepN", str(len(rep["ML"])))
    ok = all(all(rep[s]) for s in rep)
    if ok:
        uns = {s: np.array([r["unserved_kWh"] for r in rep[s]]) for s in rep}
        inn = {s: np.array([r["In_lv_max_A"] for r in rep[s]]) for s in rep}
        put("WvRepCutTA", 100 * (1 - uns["ML"].sum() / uns["TA"].sum()), "{:.0f}")
        put("WvRepCutHIST", 100 * (1 - uns["ML"].sum() / uns["HIST"].sum()), "{:.0f}")
        c = 100 * (1 - uns["ML"] / uns["TA"])
        put("WvRepCutTAMin", c.min(), "{:.0f}"); put("WvRepCutTAMax", c.max(), "{:.0f}")
        put("WvRepNMLltTA", str(int((uns["ML"] < uns["TA"]).sum()))); put("WvRepNMLltHIST", str(int((uns["ML"] < uns["HIST"]).sum())))
        put("WvRepNMLltTOU", str(int((uns["ML"] < uns["TOU"]).sum())))
        put("WvRepNInMLltTA", str(int((inn["ML"] < inn["TA"]).sum()))); put("WvRepNInMLltHIST", str(int((inn["ML"] < inn["HIST"]).sum())))
        for s in ("TOU", "TA", "HIST", "ORACLE"):
            put(f"WvRep{s}InMean", (100 * (1 - inn[s] / inn["UNC"])).mean(), "{:.0f}")
        for k, lab in (("VUF_max_pct", "VUF"), ("Sdt_max_pu", "Sdt")):
            put(f"WvRepML{lab}Mean", np.mean([100 * (1 - m[k] / u[k]) for m, u in zip(rep["ML"], rep["UNC"])]), "{:.1f}")
else:
    for k in ("WvRepMLInMean", "WvRepMLInMin", "WvRepMLInMax", "WvRepMLUns", "WvRepTAUns", "WvRepHISTUns", "WvRepUNCUns"):
        put(k, "\\textbf{??}")

# verification of the circuit models
put("WvSweepTHDmax", pd.read_csv(R("results", "v2", "pq_v2_taper_both.csv")).THDi_pct.max(), "{:.0f}")
put("WvSweepTHDmin", pd.read_csv(R("results", "v2", "pq_v2_taper_both.csv")).THDi_pct.min(), "{:.0f}")
va = R("results", "v2", "chargerA_verification.csv"); vs = R("results", "v2", "simscape_verification.csv")
if os.path.exists(va):
    c = pd.read_csv(va)
    put("WvVerPyMax", np.ceil(c.diff_pct.abs().max() * 10) / 10, "{:.1f}")
    put("WvVerPyN", str(len(c.groupby(["V", "Ecell"]))))
    with open(R("paper", "tab_verify.tex"), "w", encoding="utf8") as f:
        f.write("% AUTO-GENERATED by code/macros_v2.py\n\\begin{tabular}{@{}rrrrrrrrrrrr@{}}\n\\toprule\n"
                "Pack & EMF & \\multicolumn{2}{c}{$P_{grid}$ (W)} & \\multicolumn{2}{c}{$P_{bat}$ (W)} & \\multicolumn{2}{c}{THD$_i$ (\\%)} & "
                "\\multicolumn{2}{c}{$I_3$ (\\%)} & \\multicolumn{2}{c}{$I_5$ (\\%)}\\\\\n"
                "V & V/cell & S & P & S & P & S & P & S & P & S & P\\\\\n\\midrule\n")
        for (v, e), g in c.groupby(["V", "Ecell"]):
            g = g.set_index("quantity")
            f.write(f"{v} & {e:.2f}" + "".join(f" & {g.loc[q, 'simscape']:{fm}} & {g.loc[q, 'python']:{fm}}" for q, fm in
                    (("Pgrid_W", ".0f"), ("Pbattery_W", ".0f"), ("THDi_pct", ".1f"), ("I3_pct", ".1f"), ("I5_pct", ".1f"))) + "\\\\\n")
        # agreement over all operating points: MAE, RMSE (units of the quantity) and largest relative error
        QS = (("Pgrid_W", ".1f"), ("Pbattery_W", ".1f"), ("THDi_pct", ".2f"), ("I3_pct", ".2f"), ("I5_pct", ".2f"))
        er = {q: c[c.quantity == q].python.values - c[c.quantity == q].simscape.values for q, _ in QS}
        rel = {q: 100 * np.abs(er[q]) / np.abs(c[c.quantity == q].simscape.values) for q, _ in QS}
        f.write("\\midrule\n")
        for lab, fn, fmt in (("MAE", lambda q: np.abs(er[q]).mean(), None), ("RMSE", lambda q: np.sqrt((er[q] ** 2).mean()), None),
                             ("Max.\\ rel.\\ error (\\%)", lambda q: rel[q].max(), ".2f")):
            f.write(f"\\multicolumn{{2}}{{@{{}}l}}{{{lab}}}" + "".join(f" & \\multicolumn{{2}}{{c}}{{{fn(q):{fmt or fm}}}}" for q, fm in QS) + "\\\\\n")
        put("WvVerRelMax", max(rel[q].max() for q, _ in QS), "{:.1f}")
        put("WvVerPgMAE", np.abs(er["Pgrid_W"]).mean(), "{:.1f}"); put("WvVerPgRMSE", np.sqrt((er["Pgrid_W"] ** 2).mean()), "{:.1f}")
        put("WvVerTHDMAE", np.abs(er["THDi_pct"]).mean(), "{:.2f}"); put("WvVerTHDRMSE", np.sqrt((er["THDi_pct"] ** 2).mean()), "{:.2f}")
        f.write("\\bottomrule\n\\end{tabular}\n")
if os.path.exists(vs):
    c = pd.read_csv(vs)
    put("WvVerHalf", np.ceil(c[c.Check == "half step"].Diff_pct.abs().max() * 100) / 100, "{:.2f}")
    put("WvVerV", c[c.Quantity == "V phase-n (V)"].Diff_pct.abs().max(), "{:.1f}")
    put("WvVerIsc", c[c.Quantity == "Isc (A)"].Diff_pct.abs().max(), "{:.1f}")

# generalisation studies
import generalise_analysis
generalise_analysis.add(put, runs, R)
import extra_analysis
extra_analysis.add(put, runs, R)

# sensitivity table (supplement): effect of the garage under UNC and ML for every one-at-a-time case
SC = [("main_MIX", "Base case"), ("N5", "5 vehicles"), ("N15", "15 vehicles"), ("N20", "20 vehicles"),
      ("stress80", "DT preload 80\\,\\%"), ("stress100", "DT preload 100\\,\\%"), ("highload", "High feeder load"),
      ("locnear", "Nearest DT"), ("locmid", "Median DT"), ("lv50", "LV line 50\\,m"), ("lv300", "LV line 300\\,m"),
      ("phaseone", "All on one phase"), ("phasebal", "Balanced phases"), ("vsub105", "$V_0=1.05$\\,pu"),
      ("wolf", "ACSR Wolf"), ("route125", "Route $+25$\\,\\%")]
with open(R("paper", "tab_sens.tex"), "w", encoding="utf8") as f:
    head = ("\\toprule\nCase & Strategy & Unserved & DT peak & $\\Delta V_{gar}$ & $\\Delta V_{11}$ & VUF & $I_N$ & "
            "$\\Delta$Feeder loss & $\\Delta$Ageing\\\\\n & & kWh/yr & \\% & \\% & pu & \\% & A & kWh/yr & h/yr\\\\\n\\midrule\n")
    f.write("% AUTO-GENERATED by code/macros_v2.py\n\\begin{longtable}{@{}llrrrrrrrr@{}}\n"
            "\\caption{Effect of the garage under UNC, TA and ML-assisted charging in every sensitivity case (one year each). "
            "$\\Delta V_{gar}$: drop of the minimum garage voltage, \\% of 230\\,V; $\\Delta V_{11}$: drop of the minimum "
            "11\\,kV voltage; $\\Delta$: difference from the same case without the garage.}\\label{tab:ssens}\\\\\n"
            + head + "\\endfirsthead\n" + head + "\\endhead\n\\bottomrule\n\\endfoot\n")
    for c, lab in SC:
        b = runs.get(f"{c}_NOEV")
        for s in ("UNC", "TA", "ML"):
            r = runs.get(f"{c}_{s}")
            if not (r and b):
                continue
            f.write("%s & %s & %.0f & %.1f & %.2f & %.4f & %.2f & %.1f & %.0f & %.2f\\\\\n" % (
                lab if s == "UNC" else "", SHORT_S.get(s, s), r["unserved_kWh"], 100 * r["Sdt_max_pu"],
                100 * (b["Vgar_min_pu"] - r["Vgar_min_pu"]), b["Vmv_min_pu"] - r["Vmv_min_pu"], r["VUF_max_pct"],
                r["In_lv_max_A"], 1000 * (r["Ploss_MWh"] - b["Ploss_MWh"]), r["ageing_h_per_yr"] - b["ageing_h_per_yr"]))
    f.write("\\end{longtable}\n")
# convergence of the running annual estimate: first night after which it stays within 10 % of the year value
for s in ("UNC", "TA", "ML"):
    p = R("results", "v2", "runs", f"main_MIX_{s}_days.csv")
    if os.path.exists(p):
        u = pd.read_csv(p)["unserved"].to_numpy()
        e = 365 * np.cumsum(u) / np.arange(1, len(u) + 1)
        bad = np.nonzero(np.abs(e / e[-1] - 1) > 0.10)[0]
        put(f"WvConv{s}", str(int(bad.max()) + 2 if len(bad) else 1))
# repeatability of the LP solution: main and replicate runs with the penalty M = 1e3 (archive, where M was sufficient)
# against M = 1e4; the optimum is the same, so the difference is the spread between equally good schedules
OLD = R("results", "v2", "runs_M1e3_old"); dI, dU = [], []
for n, r in runs.items():
    p = os.path.join(OLD, n + ".json")
    if n.startswith(("main_", "rep_")) and r["strategy"] in ("VF", "TA", "HIST", "ML", "ORACLE") and os.path.exists(p):
        o = json.load(open(p)); dI.append(abs(o["In_lv_max_A"] - r["In_lv_max_A"])); dU.append(abs(o["unserved_kWh"] - r["unserved_kWh"]))
if dI:
    put("WvLPspreadN", str(len(dI))); put("WvLPspreadIMean", np.mean(dI), "{:.2f}"); put("WvLPspreadIMax", max(dI), "{:.2f}")
    put("WvLPspreadUMean", np.mean(dU), "{:.1f}"); put("WvLPspreadUMax", max(dU), "{:.1f}")
# Pareto sweep: how many TA / HIST settings are dominated (lower or equal unserved energy AND neutral current) by an ML setting
PA = {n: r for n, r in runs.items() if n.startswith("pareto_")}
if PA:
    # neutral current after the start-up week (nights 0-6 have no charging history, so the forecasts are not used)
    def _after(n):
        return float(pd.read_csv(R("results", "v2", "runs", n + "_days.csv")).set_index("day").In_lv_max.loc[7:].max())
    pt = lambda r: (r["unserved_kWh"], _after(r["name"]))
    mlp = [pt(r) for n, r in PA.items() if n.startswith("pareto_ML")]
    for s in ("TA", "HIST"):
        pts = [pt(r) for n, r in PA.items() if n.startswith("pareto_" + s)]
        put(f"WvPar{s}N", str(len(pts)))
        put(f"WvPar{s}Dom", str(sum(any(m[0] <= q[0] and m[1] <= q[1] for m in mlp) for q in pts)))
    # same count for the DT peak instead of the neutral current
    ps = lambda r: (r["unserved_kWh"], r["Sdt_max_pu"])
    mls = [ps(r) for n, r in PA.items() if n.startswith("pareto_ML")]
    for s in ("TA", "HIST"):
        pts = [ps(r) for n, r in PA.items() if n.startswith("pareto_" + s)]
        put(f"WvPar{s}DomS", str(sum(any(m[0] <= q[0] and m[1] <= q[1] for m in mls) for q in pts)))
    put("WvParMainDomN", str(sum(q[0] < pt(PA["pareto_ML_qE0.9_qD0.1"])[0] and q[1] < pt(PA["pareto_ML_qE0.9_qD0.1"])[1] for q in mlp)))
    put("WvParMLN", str(len(mlp)))
    b = min(PA, key=lambda n: PA[n]["unserved_kWh"] if n.startswith("pareto_ML") else 1e9)
    put("WvParMLBestUns", PA[b]["unserved_kWh"], "{:.0f}"); put("WvParMLBestIn", _after(b), "{:.1f}")
    put("WvParMainIn", _after("pareto_ML_qE0.9_qD0.1"), "{:.1f}"); put("WvParHISTcIn", _after("pareto_HIST_qE0.98_qD0.02"), "{:.1f}"); put("WvParTAsixIn", _after("pareto_TA_dep30.0"), "{:.1f}")
# surrogate (Task B)
sp_ = R("results", "v2", "ml", "taskB_split.json")
if os.path.exists(sp_):
    sp_ = json.load(open(sp_)); kf = lambda x: "{:,}".format(x).replace(",", "\\,")
    put("WvTBtrainRuns", str(sp_["train"]["runs"])); put("WvTBtrainN", kf(sp_["train"]["windows"]))
    put("WvTBtestRuns", str(sp_["test"]["runs"])); put("WvTBtestN", kf(sp_["test"]["windows"]))
    tb = pd.read_csv(R("results", "v2", "ml", "taskB_metrics.csv"))
    ts = jload("results", "v2", "ml", "taskB_speed.json")
    put("WvTBphys", ts["physics_s_per_window_median"], "{:.2f}"); put("WvTBms", ts["surrogate_ms_per_window"], "{:.3f}")
    piv = tb[tb.split == "test"].pivot(index="target", columns="model", values="R2")
    order = ["logFEQA", "thH_max", "Vgar_min", "VUF_max", "Sdt_max", "In_lv_max", "Ploss_kwh", "Plv_loss_kwh"]
    lab = {"logFEQA": "$\\log_{10}F_{EQA}$", "thH_max": "Max.\\ hot spot ($^\\circ$C)", "Vgar_min": "Min.\\ garage voltage (pu)",
           "VUF_max": "Max.\\ VUF (\\%)", "Sdt_max": "Max.\\ DT loading (pu)", "In_lv_max": "Max.\\ neutral current (A)",
           "Ploss_kwh": "Feeder loss (kWh/day)", "Plv_loss_kwh": "LV-line loss (kWh/day)"}
    mods = ["Ridge", "Random forest", "MLP", "XGBoost"]
    xg = tb[tb.model == "XGBoost"].pivot(index="target", columns="split", values="R2")
    for t, g in (("VUF_max", "VUF"), ("In_lv_max", "In"), ("Plv_loss_kwh", "LV"), ("logFEQA", "Age"), ("Vgar_min", "Vg"), ("Sdt_max", "Sdt")):
        put("WvTBR" + g, xg.loc[t, "test"], "{:.2f}"); put("WvTBS" + g, xg.loc[t, "stress"], "{:.2f}")
    put("WvTBXSdt", xg.loc["Sdt_max", "test_extreme"], "{:.2f}"); put("WvTBXVg", xg.loc["Vgar_min", "test_extreme"], "{:.2f}")
    sh = pd.read_csv(R("results", "v2", "ml", "taskB_shap.csv")).set_index("block").mean_abs_shap
    tot = sh[["garage demand", "other DT load", "ambient temperature", "charger counts"]].sum()
    put("WvTBshGar", 100 * sh["garage demand"] / tot, "{:.1f}"); put("WvTBshOth", 100 * sh["other DT load"] / tot, "{:.0f}")
    put("WvTBshTmp", 100 * sh["ambient temperature"] / tot, "{:.0f}")
    with open(R("paper", "tab_taskB.tex"), "w", encoding="utf8") as f:
        f.write("% AUTO-GENERATED by code/macros_v2.py\n\\begin{tabular}{@{}lrrrrrrr@{}}\n\\toprule\n"
                "Output & \\multicolumn{4}{c}{$R^2$, test} & \\multicolumn{3}{c}{XGBoost MAE}\\\\\n"
                " & Ridge & RF & MLP & XGB & test & test, top 5\\,\\% & DT stress\\\\\n\\midrule\n")
        for t in order:
            mae = [tb[(tb.target == t) & (tb.model == "XGBoost") & (tb.split == k)].MAE.iloc[0] for k in ("test", "test_extreme", "stress")]
            best = piv.loc[t, mods].max()
            f.write(lab[t] + " & " + " & ".join(("\\textbf{%.3f}" if piv.loc[t, m] == best else "%.3f") % piv.loc[t, m] for m in mods)
                    + " & " + " & ".join("%.2g" % x if x < 1 else "%.2f" % x for x in mae) + "\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
if runs:
    nt = [r["runtime_s"] / r["days"] for r in runs.values() if r.get("strategy") != "NOEV"]
    put("WvNightMinS", min(nt), "{:.1f}"); put("WvNightMaxS", max(nt), "{:.1f}")

# ---------------------------------------------------------------- write
import re as _re
_neg0 = lambda x: _re.sub(r"^-(0(?:\.0*)?)$", r"\1", x) if isinstance(x, str) else x
for _d in (M, RES):
    for _k in _d:
        _d[_k] = _neg0(_d[_k])
with open(R("paper", "numbers_v2.tex"), "w", encoding="utf8") as f:
    f.write("% numbers_v2.tex -- AUTO-GENERATED by code/macros_v2.py. Do not edit by hand.\n")
    for k in sorted(M):
        f.write("\\newcommand{\\%s}{%s}\n" % (k, M[k]))
    f.write("% per-run results: \\res{run}{metric}; a missing value prints a bold ??\n")
    f.write("\\makeatletter\\newcommand{\\res}[2]{\\@ifundefined{r@#1@#2}{\\textbf{??}}{\\csname r@#1@#2\\endcsname}}\\makeatother\n")
    for (n, k) in sorted(RES):
        f.write("\\expandafter\\def\\csname r@%s@%s\\endcsname{%s}\n" % (n, k, RES[(n, k)]))

# strategy tables (one per main case)
SL = [("UNC", "Uncontrolled"), ("TIMER", "Timer"), ("TOU", "Time-of-use rule"), ("RAND", "Random starts"), ("VF", "Valley filling"),
      ("TA", "Nameplate planner"), ("HIST", "Statistical planner"), ("ML", "ML planner"), ("ORACLE", "Perfect information")]
for case in ("MIX", "A", "B"):
    b = runs.get(f"main_{case}_NOEV")
    with open(R("paper", f"tab_strat_{case}.tex"), "w", encoding="utf8") as f:
        f.write("% AUTO-GENERATED by code/macros_v2.py\n\\begin{tabular}{@{}lrrrrrrrrr@{}}\n\\toprule\n")
        f.write("Strategy & \\multicolumn{2}{c}{Unserved} & DT peak & $\\Delta V_{gar}$ & VUF & $I_N$ & LV loss & "
                "$\\Delta$Feeder loss & TDD P95\\\\\n")
        f.write(" & kWh/yr & \\% & \\% & \\% & \\% & A & kWh/yr & kWh/yr & \\%\\\\\n\\midrule\n")
        if b:
            f.write("No garage & -- & -- & %.1f & -- & %.2f & -- & -- & -- & --\\\\\n" % (100 * b["Sdt_max_pu"], b["VUF_max_pct"]))
        for s, lab in SL:
            r = runs.get(f"main_{case}_{s}")
            if not (r and b):
                f.write("%s & \\multicolumn{9}{c}{(run pending)}\\\\\n" % lab); continue
            f.write("%s & %.0f & %.2f & %.1f & %.2f & %.2f & %.1f & %.0f & %.0f & %.1f\\\\\n" % (
                lab, r["unserved_kWh"], r["unserved_pct"], 100 * r["Sdt_max_pu"], 100 * (b["Vgar_min_pu"] - r["Vgar_min_pu"]),
                r["VUF_max_pct"], r["In_lv_max_A"], r["Plv_loss_kWh"], 1000 * (r["Ploss_MWh"] - b["Ploss_MWh"]),
                r["TDD_week_p95_max"]))
        f.write("\\bottomrule\n\\end{tabular}\n")

# parameter register (supplement, longtable rows)
def shortval(x):
    # long decimals (e.g. 4 min = 0.0666... h) are shortened for the table only
    try:
        return "%.4g" % float(x) if len(str(x)) > 10 else x
    except ValueError:
        return x


def tex_esc(x):
    x = "" if x is None or (isinstance(x, float) and np.isnan(x)) else str(x)
    for a, b in (("\\", "/"), ("&", "\\&"), ("%", "\\%"), ("_", "\\_"), ("#", "\\#"), ("~", "-"), ("^", "")):
        x = x.replace(a, b)
    return x


P_ = pd.read_csv(R("results", "v2", "parameters.csv"))
with open(R("paper", "tab_params_v2.tex"), "w", encoding="utf8") as f:
    f.write("% AUTO-GENERATED by code/macros_v2.py from results/v2/parameters.csv\n")
    for _, r in P_.iterrows():
        sens = "" if pd.isna(r.sens_lo) else "%s--%s" % (tex_esc(r.sens_lo), tex_esc(r.sens_hi))
        src = "\\cite{%s}" % r.source if isinstance(r.source, str) and r.source.strip() else "--"
        f.write("\\texttt{%s} & %s & %s & %s & %s & %s & %s\\\\\n" % (tex_esc(r.key), tex_esc(shortval(r.value)), tex_esc(r.unit),
                                                                     tex_esc(r.status), src, sens, tex_esc(r.note)))

# Simscape cluster table (supplement)
with open(R("paper", "tab_simscape.tex"), "w", encoding="utf8") as f:
    f.write("% AUTO-GENERATED by code/macros_v2.py\n\\begin{tabular}{@{}lrrrrrrrrr@{}}\n\\toprule\n")
    f.write("Case & $N$ & $P_{grid}$ (kW) & $\\eta$ & PF & DPF & THD$_i$ (\\%) & $I_3$ (\\%) & $I_N$ (A) & THD$_v$ (\\%)\\\\\n\\midrule\n")
    for c in ("MIX_N10", "A_N5", "A_N10", "A_N15", "A_N20", "B_N5", "B_N10", "B_N15", "B_N20"):
        r = cl.loc[c]
        f.write("%s & %d & %.2f & %.3f & %.3f & %.3f & %.1f & %.1f & %.1f & %.2f\\\\\n" % (
            {"MIX": "Mixed", "A": "All A", "B": "All B"}[c.split("_")[0]], r.N, r.Pgrid_kW, r.Efficiency, r.PF, r.DPF,
            r.THDi_pct, r.I3_pct, r.Ineutral_A, r.THDv_pct))
    f.write("\\bottomrule\n\\end{tabular}\n")

# Task A table (test garages)
T = em[em.split == "test"].set_index("model")
order = ["Physics (nameplate)", "Persistence", "Mean-7", "Linear regression", "SVR (RBF)", "Random forest", "MLP",
         "XGBoost", "PI-XGBoost"]
with open(R("paper", "tab_taskA.tex"), "w", encoding="utf8") as f:
    f.write("% AUTO-GENERATED by code/macros_v2.py\n\\begin{tabular}{@{}lrrrrrrrr@{}}\n\\toprule\n")
    f.write("Model & MAE & RMSE & $R^2$ & MAPE & MAE & MAE & Fit & Inference\\\\\n"
            " & (kWh) & (kWh) & & (\\%) & deep DoD & SOH$<$0.7 & (s) & ($\\mu$s)\\\\\n\\midrule\n")
    best = {c: T.loc[order, c].min() for c in ("MAE", "RMSE", "MAPE", "MAE_ext", "MAE_lowSOH")}
    bf = lambda c, v, fm: ("\\textbf{" + fm.format(v) + "}") if abs(v - best[c]) < 1e-12 else fm.format(v)
    for m_ in order:
        r = T.loc[m_]
        f.write("%s & %s & %s & %.3f & %s & %s & %s & %s & %s\\\\\n" % (
            m_, bf("MAE", r.MAE, "{:.3f}"), bf("RMSE", r.RMSE, "{:.3f}"), r.R2, bf("MAPE", r.MAPE, "{:.1f}"),
            bf("MAE_ext", r.MAE_ext, "{:.3f}"), bf("MAE_lowSOH", r.MAE_lowSOH, "{:.3f}"),
            "--" if r.fit_s == 0 else "%.1f" % r.fit_s, "--" if r.infer_us == 0 else "%.1f" % r.infer_us))
    f.write("\\bottomrule\n\\end{tabular}\n")

# vehicle table
v = pd.read_csv(R("results", "v2", "garage_vehicles.csv"))
hh = lambda x: "%02d:%02d" % (int(x) % 24, round((x % 1) * 60) % 60)
with open(R("paper", "tab_vehicles.tex"), "w", encoding="utf8") as f:
    f.write("% AUTO-GENERATED by code/macros_v2.py\n\\begin{tabular}{@{}rrllrrrrcccr@{}}\n\\toprule\n")
    f.write("$k$ & $V$ (V) & Chem. & Chg. & $A$ (Ah) & SOH & $C$ (kWh) & $P_{dc}$ (kW) & Phase & "
            "Plug-in & Plug-out & DoD\\\\\n\\midrule\n")
    for _, r in v.iterrows():
        f.write("%d & %.0f & %s & %s & %.1f & %.2f & %.2f & %.2f & %s & %s & %s & %.2f\\\\\n" %
                (r.k + 1, r.V, "LI" if r.chem == "LI" else "LA", r.charger, r.Ah, r.SOH, r.C_kWh, r.Pdc_kW,
                 "abc"[int(r.phase) - 1], hh(r.mu_arr_h), hh(r.mu_dep_h), r.mu_dod))
    f.write("\\bottomrule\n\\end{tabular}\n")
print(len(M), "macros;", len(runs), "runs available")
