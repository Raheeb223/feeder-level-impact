"""Run-based sections of the third-stage analysis; called by analyse_r3.py. Each section is skipped until its runs exist."""
import json, os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda *p: os.path.join(ROOT, *p)
D1, D2, D3 = R("results", "v2", "runs"), R("results", "v2", "runs_r2"), R("results", "v2", "runs_r3")
REP = list(range(201, 226)); G3 = [0] + REP
OLD6 = ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE")
NEW = ("RATIO", "EWMA", "LRP", "MLA", "MLN")
LAB = {"UNC": "Uncontrolled", "TOU": "23:00 start", "TA": "Nameplate planner", "HIST": "Statistical quantiles", "RATIO": "Running ratio",
       "EWMA": "Smoothed ratio", "LRP": "Linear regression", "ML": "PI-XGBoost", "MLA": "PI-XGBoost, adaptive", "MLN": "PI-XGBoost, neutral term",
       "ORACLE": "Perfect information"}
PLANNERS = ("TA", "HIST", "RATIO", "EWMA", "LRP", "ML", "MLA", "MLN")


def name_mix(g, s):
    if s in NEW:
        return f"r3_g{g}_{s}", D3
    return (f"main_MIX_{s}", D2) if g == 0 else (f"rep_g{g}_{s}", D2)


def name_A(g, s):
    return f"r3A_g{g}_{s}", D3


def name_tun(g, s):
    """Planners at the settings chosen on the validation garages (rule U), same 26 garages."""
    if s == "UNC":
        return name_mix(g, s)
    ch = json.load(open(os.path.join(ROOT, "results", "v2", "tuning_choice_r3.json" if s == "RATIO" else "tuning_choice.json")))
    par = ch["U"][s]
    tag = "_".join(f"{k}{v}" for k, v in sorted(par.items()))
    return f"tun_g{g}_{s}_{tag}", (D3 if s == "RATIO" else D2)


def collect(namef, strats, gs, metrics):
    """{strategy: list of metric dicts}, only strategies complete for all garages."""
    out = {}
    for s in strats:
        rows = [metrics(*namef(g, s)) for g in gs]
        if all(r is not None for r in rows):
            out[s] = rows
    return out


def main(M, SUM, put, J, days, metrics, boot_mean, boot_ratio_cut, pval, PVALS):
    shift_table(put, J)
    tabs = {}
    for tag, namef, strats in (("Mix", name_mix, OLD6 + NEW), ("A", name_A, ("UNC", "TOU", "TA", "HIST", "RATIO", "ML", "MLN", "ORACLE")),
                                 ("Tun", name_tun, ("UNC", "TA", "HIST", "RATIO", "ML"))):
        C = collect(namef, strats, G3, metrics)
        if "UNC" not in C or len(C) < 3:
            continue
        arr = lambda s, k: np.array([r[k] for r in C[s]], float)
        rows = []
        for s in C:
            nd = boot_mean(arr(s, "ND")); m90 = boot_mean(arr(s, "m90")); m80 = boot_mean(arr(s, "m80"))
            cut99 = boot_ratio_cut(arr(s, "In99"), arr("UNC", "In99")) if s != "UNC" else (0, 0, 0)
            cutmx = boot_ratio_cut(arr(s, "Inaft"), arr("UNC", "Inaft")) if s != "UNC" else (0, 0, 0)
            rows.append(dict(s=s, ND=nd, m90=m90, m80=m80, cut99=cut99, cutmx=cutmx, Sdt=100 * arr(s, "Sdt").mean(),
                             In99=arr(s, "In99").mean(), Plv=arr(s, "Plv").mean()))
            k = f"Wt{tag}{s}"
            put(k + "ND", nd[0], "{:.1f}"); put(k + "NDlo", nd[1], "{:.1f}"); put(k + "NDhi", nd[2], "{:.1f}")
            put(k + "Mn", m90[0], "{:.1f}"); put(k + "Me", m80[0], "{:.1f}")
            put(k + "Cut", cut99[0]); put(k + "Cutlo", cut99[1]); put(k + "Cuthi", cut99[2])
            put(k + "CutMx", cutmx[0]); put(k + "InNn", arr(s, "In99").mean(), "{:.1f}")
        put(f"Wt{tag}N", str(len(G3)))
        tabs[tag] = rows
        # paired tests on the energy not delivered, one family per garage set
        for a, b in (("RATIO", "TA"), ("RATIO", "HIST"), ("ML", "RATIO"), ("ML", "HIST"), ("ML", "TA"), ("EWMA", "RATIO"),
                     ("LRP", "RATIO"), ("MLA", "ML"), ("MLN", "ML")):
            if a in C and b in C:
                p = pval(arr(a, "ND"), arr(b, "ND"), f"{tag}:{a}-{b}:ND")
                put(f"Wt{tag}P{a}{b}", "<0.001" if p < 0.001 else f"{p:.3f}")
                put(f"Wt{tag}Win{a}{b}", str(int((arr(a, "ND") < arr(b, "ND")).sum())))
                put(f"Wt{tag}Diff{a}{b}", 100 * (1 - arr(a, "ND").sum() / max(arr(b, "ND").sum(), 1e-9)))
        for s in PLANNERS:
            if s in C:
                pval(arr(s, "In99"), arr("UNC", "In99"), f"{tag}:{s}-UNC:In99")
        SUM[f"rep_{tag}"] = [{k: (list(v) if isinstance(v, tuple) else v) for k, v in r.items()} for r in rows]
    for tag, rows in tabs.items():
        write_rep_table(tag, rows)
    # the 25 replicate garages of Table tab:rep (no case-study garage), with its metric: mean over garages of the
    # reduction of the annual maximum neutral current against uncontrolled charging
    C = collect(name_mix, OLD6 + NEW, REP, metrics)
    if "UNC" in C and "ML" in C:
        arr = lambda s, k: np.array([r[k] for r in C[s]], float)
        for s in C:
            k = f"WtRep{s}"
            put(k + "U", arr(s, "U").mean(), "{:.0f}"); put(k + "ND", arr(s, "ND").mean(), "{:.0f}")
            put(k + "Me", arr(s, "m80").mean(), "{:.1f}")
            if s != "UNC":
                put(k + "InCut", np.mean(100 * (1 - arr(s, "In") / arr("UNC", "In"))), "{:.0f}")
        put("WtRepN", str(len(REP)))
        for a, b in (("ML", "RATIO"), ("ML", "TA"), ("ML", "HIST"), ("RATIO", "TA"), ("RATIO", "HIST")):
            if a in C and b in C:
                put(f"WtRepDiff{a}{b}", 100 * (1 - arr(a, "ND").sum() / arr(b, "ND").sum()), "{:.0f}")
    # all-A garages: share of mornings and neutral current against the mixed garages
    if "Mix" in tabs and "A" in tabs:
        u = {r["s"]: r for r in tabs["A"]}; m = {r["s"]: r for r in tabs["Mix"]}
        put("WtAInUNC", u["UNC"]["In99"], "{:.0f}"); put("WtMixInUNC", m["UNC"]["In99"], "{:.0f}")
    # Holm over all tests collected so far
    if PVALS:
        p = np.array([x[1] for x in PVALS]); o = np.argsort(p); m_ = len(p)
        adj = np.maximum.accumulate(np.minimum(1, (m_ - np.arange(m_)) * p[o]))
        sig_raw = int((p < 0.05).sum()); sig_holm = int((adj < 0.05).sum())
        put("WtHolmM", str(sig_raw)); put("WtHolmN", str(sig_holm)); put("WtHolmT", str(m_))
        SUM["holm"] = [dict(test=PVALS[i][0], p=float(PVALS[i][1]), p_holm=float(a)) for i, a in zip(o, adj)]
    # many garages with explicit LV lines
    p = R("results", "v2", "multi_garage_lv.csv")
    if os.path.exists(p):
        X = pd.read_csv(p); lv = X[X["mode"] == "lv"]
        if len(lv):
            put("WtMgLvKmax", str(int(lv.K.max())))
            K = lv.K.max(); bal = X[X["mode"] == "bal"]
            m = lambda D, s, c: D[(D.K == K) & (D.strategy == s)][c]
            put("WtMgLvVmv", m(lv, "UNC", "Vmv_min").mean(), "{:.3f}")
            put("WtMgLvSdt", 100 * m(lv, "UNC", "Sdt_max").max(), "{:.0f}")
            put("WtMgLvSdtBal", 100 * m(bal, "UNC", "Sdt_max").max(), "{:.0f}")
            put("WtMgLvVgar", m(lv, "UNC", "Vgar_min_pu").min(), "{:.3f}")
            put("WtMgLvVUF", m(lv, "UNC", "VUF_max_pct").max(), "{:.1f}")
            put("WtMgLvNvn", str(int(m(lv, "UNC", "n_gar_v90").max())))
            put("WtMgLvInCut", 100 * (1 - m(lv, "ML", "In_max_A").mean() / m(lv, "UNC", "In_max_A").mean()), "{:.0f}")
            p0 = bal[bal.K == 0]["Phead_max_kW"].mean()
            add = {s: m(bal, s, "Phead_max_kW").mean() - p0 for s in ("UNC", "ML", "MLF")}
            put("WtMgFsigCut", 100 * (1 - add["MLF"] / add["UNC"]), "{:.0f}")
            put("WtMgMLCutChk", 100 * (1 - add["ML"] / add["UNC"]), "{:.0f}")


def ci(t, f="{:.1f}"):
    return f"{f.format(t[0])} [{f.format(t[1])}, {f.format(t[2])}]"


def write_rep_table(tag, rows):
    L = [r"\begin{tabular}{@{}lrrrr@{}}", r"\toprule",
         r"Strategy & Not delivered (kWh/yr) & Mornings $<$90\,\%/$<$80\,\% & $I_n$ P99 cut (\%) & $S_{DT}$ peak (\%)\\", r"\midrule"]
    for r in rows:
        L.append(f"{LAB[r['s']]} & {ci(r['ND'])} & {r['m90'][0]:.1f}/{r['m80'][0]:.1f} & "
                 + ("--" if r["s"] == "UNC" else ci(r["cut99"], "{:.0f}")) + f" & {r['Sdt']:.1f}\\\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(R("paper", f"tab_rep{tag}_r3.tex"), "w", encoding="utf8").write("\n".join(L) + "\n")


SHLAB3 = {"early": "Plug-out 1.5\\,h earlier", "irregular": "Day-to-day variation doubled", "aged": "LA SOH 0.40--0.60",
          "roadtest": "Usable LA capacity 10--36\\,Ah", "socnoise": "SOC-estimate error doubled",
          "socbias": "SOC estimate biased high", "light": "Shallow use (mean DoD 0.5)",
          "latedeep": "Later plug-in, deeper discharge", "regime": "Working hours change mid-year", "restday": "Weekly rest day"}
SHG3 = range(401, 417)
SHS = ("UNC", "TA", "HIST", "RATIO", "ML", "MLDR", "MLA")


def shift_table(put, J):
    """Behaviour shift: 10 scenarios x 16 garages, forecasts (ml_r3.py shift) and one-year runs."""
    p = R("results", "v2", "ml", "r3_shift.csv")
    if not os.path.exists(p):
        return
    F = pd.read_csv(p).set_index(["scenario", "kind", "model"])["value"]
    rows = []
    for sc in SHLAB3:
        rr = {s: [J(f"r3sh_{sc}_g{g}_{s}") for g in SHG3] for s in SHS}
        if not all(all(v) for v in rr.values()):
            continue
        u = {s: np.array([r["unserved_kWh"] for r in rr[s]]) for s in SHS}
        need = np.mean([r["E_need_MWh"] for r in rr["UNC"]]) * 1e3
        I = {s: np.array([r["In_lv_max_A"] for r in rr[s]]) for s in SHS}
        f = lambda k, m: F[(sc, k, m)]
        rows.append(dict(sc=sc, **{s: 100 * u[s].mean() / need for s in SHS},
                         **{"n" + s: int((u["ML"] < u[s]).sum()) for s in ("TA", "HIST", "RATIO")},
                         nDRH=int((u["MLDR"] < u["HIST"]).sum()), nRH=int((u["RATIO"] < u["HIST"]).sum()),
                         cut=100 * np.mean(1 - I["ML"] / I["UNC"]), cutR=100 * np.mean(1 - I["RATIO"] / I["UNC"]),
                         phys=f("mae", "Nameplate"), mean7=f("mae", "Mean-7"), lr=f("mae", "Linear regression"),
                         pi=f("mae", "PI-XGBoost"), dr=f("mae", "PI-XGBoost (DR)"), ratio=f("mae", "Running ratio"),
                         cE=f("covE", "ML"), cD=f("covD", "ML"), cEr=f("covE", "RATIO"), cDr=f("covD", "RATIO")))
    if not rows:
        return
    S = pd.DataFrame(rows).set_index("sc"); n = len(SHG3)
    put("WtShN", str(len(S))); put("WtShG", str(n))
    W = lambda c: str(int(c.sum()))
    put("WtShNpiMean", W(S.pi < S.mean7)); put("WtShNdrMean", W(S.dr < S.mean7)); put("WtShNratioMean", W(S.ratio < S.mean7))
    put("WtShNpiRatio", W(S.pi < S.ratio))
    for s in ("TA", "HIST", "RATIO"):
        put(f"WtShNwin{s}", W(S["ML"] < S[s]))
    put("WtShNwinDRH", W(S["MLDR"] < S["HIST"])); put("WtShNwinRH", W(S["RATIO"] < S["HIST"]))
    put("WtShNwinRTA", W(S["RATIO"] < S["TA"])); put("WtShNwinAH", W(S["MLA"] < S["HIST"]))
    put("WtShCutMin", S.cut.min(), "{:.0f}"); put("WtShCutMax", S.cut.max(), "{:.0f}")
    put("WtShCEmin", 100 * S.cE.min(), "{:.0f}"); put("WtShCEmax", 100 * S.cE.max(), "{:.0f}")
    put("WtShCErMin", 100 * S.cEr.min(), "{:.0f}"); put("WtShCErMax", 100 * S.cEr.max(), "{:.0f}")
    put("WtShNomMAE", F[("none", "mae", "PI-XGBoost")], "{:.3f}")
    for sc in S.index:
        t = sc.capitalize()
        for k in ("pi", "mean7", "ratio", "dr", "phys"):
            put(f"WtSh{t}{k.replace('7', '')}", S.loc[sc, k], "{:.2f}")
        for k in SHS:
            put(f"WtSh{t}{k}", S.loc[sc, k], "{:.2f}")
    put("WtShRoadBias", F.get(("roadtest", "bias", "PI-XGBoost"), np.nan), "{:.2f}")
    L = ["% AUTO-GENERATED by code/analyse_r3_runs.py", r"\begin{tabular}{@{}lrrrrrrrrrrrrrrr@{}}", r"\toprule",
         r" & \multicolumn{6}{c}{MAE of the energy forecast (kWh)} & \multicolumn{2}{c}{Coverage (\%)} & "
         r"\multicolumn{6}{c}{Unserved (\% of need)} & ML$<$\\",
         r"\cmidrule(lr){2-7}\cmidrule(lr){8-9}\cmidrule(lr){10-15}",
         r"Scenario & Phys. & Mean-7 & Ratio & LR & PI & PI-DR & $q_E$ & $q_D$ & UNC & TA & HIST & RATIO & ML & ML-DR & HIST\\", r"\midrule"]
    for sc in S.index:
        r = S.loc[sc]; m = min(r.phys, r.mean7, r.ratio, r.lr, r.pi, r.dr)
        b = lambda x: ("\\textbf{%.2f}" if x == m else "%.2f") % x
        L.append(f"{SHLAB3[sc]} & {b(r.phys)} & {b(r.mean7)} & {b(r.ratio)} & {b(r.lr)} & {b(r.pi)} & {b(r.dr)} & "
                 f"{100*r.cE:.0f} & {100*r.cD:.0f} & {r.UNC:.2f} & {r.TA:.2f} & {r.HIST:.2f} & {r.RATIO:.2f} & {r.ML:.2f} & "
                 f"{r.MLDR:.2f} & {int(r.nHIST)}/{n}\\\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(R("paper", "tab_shift_r3.tex"), "w", encoding="utf8").write("\n".join(L) + "\n")
