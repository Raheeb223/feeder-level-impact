"""Third-stage analyses -> paper/numbers_r3.tex (\\Wt... macros), paper/tab_*_r3.tex and results/v2/r3_summary.json.
Sections run only when their inputs exist, so the script can be re-run while the runs are in progress.
Usage: python analyse_r3.py"""
import json, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, norm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda *p: os.path.join(ROOT, *p)
D1, D2, D3 = R("results", "v2", "runs"), R("results", "v2", "runs_r2"), R("results", "v2", "runs_r3")
REP = list(range(201, 226)); G3 = [0] + REP
M = {}
SUM = {}


def put(k, v, fmt="{:.0f}"):
    if isinstance(v, str):
        M[k] = v
    elif v is None or (isinstance(v, float) and not np.isfinite(v)):
        return
    else:
        s = fmt.format(v)
        M[k] = "0" if re.fullmatch(r"-0(\.0*)?", s) else s


def J(name, d=None):
    for dd in ([d] if d else [D3, D2, D1]):
        p = os.path.join(dd, name + ".json")
        if os.path.exists(p):
            return json.load(open(p))
    return None


def days(name, d=None):
    for dd in ([d] if d else [D3, D2, D1]):
        p = os.path.join(dd, name + "_days.csv")
        if os.path.exists(p):
            return pd.read_csv(p)
    return None


def metrics(name, d=None):
    r = J(name, d)
    if r is None:
        return None
    x = days(name, d)
    out = dict(ND=r.get("ND_kWh", np.nan), U=r["unserved_kWh"], m80=r.get("mornings_soc80", np.nan),
               m90=r.get("mornings_soc90", np.nan), In=r["In_lv_max_A"], Sdt=r["Sdt_max_pu"], VUF=r["VUF_max_pct"],
               Plv=r["Plv_loss_kWh"], Vg=r["Vgar_min_pu"], need=1e3 * r["E_need_MWh"], age=r["ageing_h_per_yr"],
               thH=r["thH_max_C"], TDD=r.get("TDD_week_p95_max", np.nan), raw=r)
    if x is not None:
        out["In95"] = float(np.percentile(x.In_lv_max, 95)); out["In99"] = float(np.percentile(x.In_lv_max, 99))
        out["Inaft"] = float(x.In_lv_max.iloc[7:].max())
        if "ND_new" in x:
            out["ND"] = float(x.ND_new.sum())
    return out


def boot_mean(a, n=10000, seed=1):
    a = np.asarray(a, float); rs = np.random.default_rng(seed); i = rs.integers(0, len(a), (n, len(a)))
    m = a[i].mean(1)
    return a.mean(), np.percentile(m, 2.5), np.percentile(m, 97.5)


def boot_ratio_cut(a, b, n=10000, seed=1):
    """100 (1 - sum a / sum b) with a 95 % bootstrap interval over garages."""
    a = np.asarray(a, float); b = np.asarray(b, float); rs = np.random.default_rng(seed); i = rs.integers(0, len(a), (n, len(a)))
    c = 100 * (1 - a[i].sum(1) / b[i].sum(1))
    return 100 * (1 - a.sum() / b.sum()), np.percentile(c, 2.5), np.percentile(c, 97.5)


PVALS = []


def pval(a, b, tag):
    a = np.asarray(a); b = np.asarray(b)
    p = 1.0 if np.allclose(a, b) else float(wilcoxon(a, b).pvalue)
    PVALS.append((tag, p))
    return p


# ===================================================================== data and design checks
def static():
    import garage_model as G
    import params_v2 as PV
    sel = pd.read_csv(R("data", "feeder", "selection.csv"))
    a = sel[sel.nDT > 0]; j = sel[sel.selected == 1].iloc[0]
    put("WtSelPctDT", 100 * (a.nDT < j.nDT).mean()); put("WtSelPctKVA", 100 * (a.kVA < j.kVA).mean())
    put("WtSelKvaDT", j.kVA / j.nDT); put("WtSelKvaMed", (a.kVA / a.nDT).median())
    # Table 33 (Jul-Oct 2023) against Table 34 (FY 2022-23) of the DPDC executive summary
    L = open(R("data", "raw_dpdc", "docs", "Executive_summary_October_2023.txt"), encoding="utf-8", errors="ignore").read().splitlines()
    i33 = next(i for i, l in enumerate(L) if l.strip() == "Table-33")
    i34 = next(i for i, l in enumerate(L) if "Year wise Feeder System Loss Reporting Year" in l)
    fy, t4 = {}, {}
    for l in L[i34:]:          # Table 34 rows must satisfy import, sold and loss % together
        for m in re.finditer(r"(?:^|\s)\d{1,3}\s+([A-Za-z][A-Za-z0-9 .,&/()'-]*?)\s+(\d{5,9})\s+(\d{5,9})\s+(-?\d+\.\d+)", l):
            imp, sold, ls = int(m.group(2)), int(m.group(3)), float(m.group(4))
            if abs(100 * (imp - sold) / imp - ls) < 0.06:
                fy.setdefault(m.group(1).strip().lower(), []).append(imp)
    for l in L[i33:i34]:       # Table 33 rows must be complete: the four-month total is >= 3x every monthly import
        m = re.match(r"\s*\d{1,3}\s+([A-Za-z][A-Za-z0-9 .,&/()'-]*?)\s+\d.*\s(\d{5,9})\s+(\d{5,9})\s*$", l)
        if not m:
            continue
        mon = [int(t) for t in l.split()[:-2] if re.fullmatch(r"\d{5,9}", t)]
        if int(m.group(2)) >= int(m.group(3)) and mon and int(m.group(2)) >= 3 * max(mon):
            t4.setdefault(m.group(1).strip().lower(), []).append(int(m.group(2)))
    ks = [k for k in t4 if len(t4[k]) == 1 and len(fy.get(k, [])) == 1 and fy[k][0] > 1e6]
    rat = np.array([(t4[k][0] / 123) / (fy[k][0] / 365) for k in ks])
    put("WtImpN", str(len(rat))); put("WtImpMed", np.median(rat), "{:.1f}")
    put("WtImpQlo", np.percentile(rat, 25), "{:.1f}"); put("WtImpQhi", np.percentile(rat, 75), "{:.1f}")
    import datetime
    Dp = np.loadtxt(R("data", "base_profile_2023.csv"), delimiter=",")
    mon = np.array([(datetime.date(2023, 1, 1) + datetime.timedelta(int(d))).month for d in range(Dp.shape[0])])
    put("WtImpPGCB", 100 * (Dp[(mon >= 7) & (mon <= 10)].mean() / Dp.mean() - 1))
    x = pd.read_excel(R("data", "raw_pgcb", "PGCB_date_power_demand.xlsx"))
    x["datetime"] = pd.to_datetime(x.datetime)
    y = x[(x.datetime >= "2023-01-01") & (x.datetime < "2024-01-01") & (x.demand_mw > 2000) & (x.demand_mw < 30000)]
    put("WtShedPct", 100 * y.load_shedding.sum() / y.demand_mw.sum(), "{:.1f}")
    # share of plug-ins after 21:00 (truncated normal of the population and the within-driver spread)
    rs = np.random.default_rng(3); arr = []
    for g in range(1, 41):
        veh = G.make_garage(g); beh = G.behaviour(veh, 365, g); arr.append(beh["arr"].ravel())
    arr = np.concatenate(arr)
    put("WtArrAfter", 100 * (arr >= 21.0).mean()); put("WtArrMin", arr.min(), "{:.1f}")


def thermal_check():
    p = R("results", "v2", "thermal_analytic_check.json")
    if not os.path.exists(p):
        return
    e = json.load(open(p))
    put("WtThermAnaExp", str(int(np.ceil(np.log10(max(e["max_K"], 1e-16))))))


def shift_roadtest():
    """Forecast error in the shift scenario with small usable capacities (contains the road-test pack)."""
    p = R("results", "v2", "ml", "taskA_shift.csv")
    if not os.path.exists(p):
        return
    d = pd.read_csv(p); d = d[d.scenario == "roadtest"].set_index(["training", "model"])
    pi = d.loc[("nominal", "PI-XGBoost")]
    put("WtRtPIMAE", float(pi.MAE), "{:.2f}"); put("WtRtMeanMAE", float(d.loc[("-", "Mean-7"), "MAE"]), "{:.2f}")
    put("WtRtPIBias", float(pi.bias), "{:.2f}")
    h = pd.read_csv(p); h = h[(h.scenario == "none") & (h.model == "quantiles HIST")]
    put("WtHistCovD", 100 * float(h.covD10.iloc[0]), "{:.0f}")     # departures before the statistical 0.1 plug-out quantile


def superpos():
    p = R("results", "v2", "r3_superpos_summary.csv")
    if not os.path.exists(p):
        return
    S = pd.read_csv(p).set_index("case")
    e = S.loc[["E205", "E215", "E230", "E240"], "Ih_err_pct"]
    put("WtSupEmin", e.min(), "{:.1f}"); put("WtSupEmax", e.max(), "{:.1f}")
    put("WtSupBg", S.loc["BG30", "Ih_err_pct"], "{:.1f}"); put("WtSupBgTHDv", S.loc["BG30", "THDv_sim"], "{:.1f}")
    P0 = S.loc["E215", "P_sim_kW"]
    put("WtSupVloP", 100 * (S.loc["Vlo", "P_sim_kW"] / P0 - 1)); put("WtSupVhiP", 100 * (S.loc["Vhi", "P_sim_kW"] / P0 - 1))
    put("WtSupVloH", S.loc["Vlo", "Ih_err_pct"]); put("WtSupVhiH", S.loc["Vhi", "Ih_err_pct"])
    LBL = {"E205": "EMF 2.05\\,V", "E215": "EMF 2.15\\,V (design)", "E230": "EMF 2.30\\,V", "E240": "EMF 2.40\\,V",
           "Vlo": "Supply $-5$\\,\\%", "Vhi": "Supply $+5$\\,\\%", "BG30": "30\\,\\% rectifier load"}
    with open(R("paper", "tab_superpos_r3.tex"), "w", encoding="utf8", newline="\n") as f:
        f.write("% AUTO-GENERATED by code/analyse_r3.py\n\\begin{tabular}{@{}lrrrrrrrr@{}}\n\\toprule\n"
                "Operating point & $P$ full & $P$ sup. & THD$_v$ & THD$_i$ full & THD$_i$ sup. & $\\Delta I_1$ & $\\Delta I_h$ & $\\Delta I_{n,3}$\\\\\n"
                " & kW & kW & \\% & \\% & \\% & \\% & \\% & \\%\\\\\n\\midrule\n")
        for k in LBL:
            r = S.loc[k]
            f.write(f"{LBL[k]} & {r.P_sim_kW:.2f} & {r.P_sup_kW:.2f} & {r.THDv_sim:.2f} & {r.THDi_sim:.1f} & {r.THDi_sup:.1f} & "
                    f"{r.I1_err_pct:+.1f} & {r.Ih_err_pct:+.1f} & {r.In3_err_pct:+.1f}\\\\\n")
        E4 = S.loc[["E205", "E215", "E230", "E240"]]
        f.write("\\midrule\n" + "".join(f"{lab} (EMF points) & & & & & & {fn(E4.I1_err_pct):.1f} & {fn(E4.Ih_err_pct):.1f} & {fn(E4.In3_err_pct):.1f}\\\\\n"
                for lab, fn in (("MAE", lambda x: x.abs().mean()), ("RMSE", lambda x: np.sqrt((x ** 2).mean())))))
        f.write("\\bottomrule\n\\end{tabular}\n")
    elast = (S.loc["Vhi", "P_sim_kW"] - S.loc["Vlo", "P_sim_kW"]) / P0 / 0.10          # dP/P per dV/V
    put("WtElast", elast, "{:.0f}")
    pcc = json.load(open(R("results", "v2", "garage_pcc.json")))
    x = days("main_MIX_UNC", D2)
    dv = 100 * (x.Vgar_min * 230.0 / pcc["Vgar_night_V"] - 1)
    lo, hi = np.percentile(dv, 5), np.percentile(dv, 95)
    spread = max(abs(lo), abs(hi))
    put("WtVgarSpread", spread, "{:.1f}"); put("WtVgarPerr", elast * spread, "{:.0f}")
    SUM["superpos"] = S.reset_index().to_dict("records")


# ===================================================================== forecasts (no power flow)
def ml():
    p = R("results", "v2", "ml", "r3_base.csv")
    if os.path.exists(p):
        B = pd.read_csv(p).pivot(index="model", columns="kind", values="value")
        for k, lab in (("Running ratio", "Ratio"), ("Smoothed ratio", "Ewma"), ("Mean-7", "Mean"), ("Linear regression", "LR"),
                       ("PI-XGBoost", "PI"), ("XGBoost", "XGB"), ("Nameplate", "Phys")):
            put(f"WtFcMAE{lab}", B.loc[k, "mae"], "{:.2f}")
        for k, lab in (("HIST", "HIST"), ("RATIO", "RATIO"), ("EWMA", "EWMA"), ("LRP", "LRP"), ("ML", "ML"), ("MLA", "MLA"), ("ML-DR", "MLDR")):
            put(f"WtCovE{lab}", 100 * B.loc[k, "covE"]); put(f"WtCovD{lab}", 100 * B.loc[k, "covD"])
    p = R("results", "v2", "ml", "r3_small.csv")
    if os.path.exists(p):
        S = pd.read_csv(p)
        g = S.groupby(["n_garages", "n_nights", "model"])[["MAE", "MAE_deep"]].mean().reset_index()
        SUM["small"] = g.to_dict("records")
        for (ng, nd), lab in (((1, 30), "Tiny"), ((5, 90), "Small"), ((40, 365), "Full")):
            q = g[(g.n_garages == ng) & (g.n_nights == nd)].set_index("model")
            if len(q):
                for k, l2 in (("PI-XGBoost", "PI"), ("XGBoost", "XGB"), ("Linear regression", "LR"), ("Running ratio", "Ratio")):
                    put(f"WtSd{lab}{l2}", q.loc[k, "MAE"], "{:.2f}"); put(f"WtSd{lab}{l2}Deep", q.loc[k, "MAE_deep"], "{:.2f}")
        # in how many small-data settings (<= 10 garages, <= 90 nights) does PI-XGBoost have the lowest deep-discharge MAE
        sm = g[(g.n_garages <= 10) & (g.n_nights <= 90)]
        w = sm.loc[sm.groupby(["n_garages", "n_nights"]).MAE_deep.idxmin()]
        put("WtSdPIdeepWins", str(int((w.model == "PI-XGBoost").sum()))); put("WtSdN", str(len(w)))
        w2 = sm.loc[sm.groupby(["n_garages", "n_nights"]).MAE.idxmin()]
        put("WtSdPIallWins", str(int((w2.model == "PI-XGBoost").sum())))
        put("WtSdLRallWins", str(int((w2.model == "Linear regression").sum())))
    p = R("results", "v2", "ml", "r3_shift.csv")
    if os.path.exists(p):
        SUM["shift_fc"] = pd.read_csv(p).to_dict("records")


def param_sens():
    """Sensitivity to the battery and charger efficiencies (one year, case-study garage) -> paper/tab_param_r3.tex."""
    cases = (("Base case ($\\eta_b=0.70$, charger A model)", "main_MIX_{}", D1), ("Lead-acid $\\eta_b=0.60$", "r3eta60_{}", D3),
             ("Lead-acid $\\eta_b=0.85$", "r3eta85_{}", D3), ("Charger A efficiency 0.80", "eff80MIX_{}", D1))
    rows = []
    for lab, pat, d in cases:
        r = {s: J(pat.format(s), d) for s in ("UNC", "TA", "ML")}
        if any(v is None for v in r.values()):
            continue
        rows.append((lab, 1e3 * r["UNC"]["E_need_MWh"], 100 * r["UNC"]["Sdt_max_pu"], r["UNC"]["TDD_week_p95_max"],
                     r["UNC"]["unserved_kWh"], r["TA"]["unserved_kWh"], r["ML"]["unserved_kWh"],
                     100 * (1 - r["ML"]["In_lv_max_A"] / r["UNC"]["In_lv_max_A"])))
    if len(rows) < 2:
        return
    with open(R("paper", "tab_param_r3.tex"), "w", encoding="utf8", newline="\n") as f:
        f.write("% AUTO-GENERATED by code/analyse_r3.py\n\\begin{tabular}{@{}lrrrrrrr@{}}\n\\toprule\n"
                "Case & Need & $S_{DT}$ peak & TDD & \\multicolumn{3}{c}{Unserved (kWh/yr)} & Neutral cut\\\\\n"
                " & MWh/yr & \\% & \\% & UNC & TA & ML & ML (\\%)\\\\\n\\midrule\n")
        for r in rows:
            f.write(f"{r[0]} & {r[1] / 1e3:.1f} & {r[2]:.1f} & {r[3]:.1f} & {r[4]:.0f} & {r[5]:.0f} & {r[6]:.0f} & {r[7]:.0f}\\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    b = {r[0][:8]: r for r in rows}
    put("WtParNeedLo", rows[1][1] / 1e3, "{:.1f}"); put("WtParNeedHi", rows[2][1] / 1e3, "{:.1f}")
    put("WtParCutMin", min(r[7] for r in rows)); put("WtParCutMax", max(r[7] for r in rows))


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    for f in (static, thermal_check, shift_roadtest, superpos, param_sens, ml):
        f()
    try:
        import analyse_r3_runs as RR            # run-based sections (filled in as the runs finish)
        RR.main(M, SUM, put, J, days, metrics, boot_mean, boot_ratio_cut, pval, PVALS)
    except ImportError:
        pass
    with open(R("paper", "numbers_r3.tex"), "w", encoding="utf8") as f:
        f.write("% AUTO-GENERATED by code/analyse_r3.py\n")
        for k in sorted(M):
            f.write("\\newcommand{\\%s}{%s}\n" % (k, M[k]))
    json.dump(SUM, open(R("results", "v2", "r3_summary.json"), "w"), indent=1, default=float)
    print(len(M), "macros")
