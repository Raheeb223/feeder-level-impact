"""Revision analyses (results/v2/runs_r2):
  tune    choose every planner's setting on the validation garages 41-50 -> results/v2/tuning_choice.json
  macros  paper/numbers_r2.tex (\\Wr... macros) and results/v2/r2_summary.csv
Rules (fixed before the replicates were evaluated):
  U  least mean unserved energy (departure shortfall) on the validation garages
  B  least  mean U / mean U_UNC + mean In / mean In_UNC  (In: maximum LV neutral current after the first week)
"""
import json, os, sys
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda *p: os.path.join(ROOT, *p)
RUNS = R("results", "v2", "runs_r2")
OLD = R("results", "v2", "runs")
REP = list(range(201, 226))
VAL = list(range(41, 51))
M = {}


def put(k, v, fmt="{:.0f}"):
    M[k] = fmt.format(v) if not isinstance(v, str) else v


def J(name, d=RUNS):
    p = os.path.join(d, name + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def after(name, d=RUNS):
    return float(pd.read_csv(os.path.join(d, name + "_days.csv")).set_index("day").In_lv_max.loc[7:].max())


def boot_cut(a, b, n=10000, seed=1):
    """95 % bootstrap interval (over garages) of 100 (1 - sum a / sum b)."""
    rs = np.random.default_rng(seed); a = np.asarray(a); b = np.asarray(b); k = len(a)
    i = rs.integers(0, k, (n, k))
    c = 100 * (1 - a[i].sum(1) / b[i].sum(1))
    return 100 * (1 - a.sum() / b.sum()), np.percentile(c, 2.5), np.percentile(c, 97.5)


def pval(a, b):
    a = np.asarray(a); b = np.asarray(b)
    if np.allclose(a, b):
        return 1.0
    return float(wilcoxon(a, b).pvalue)


def ptex(p):
    return "<0.001" if p < 0.001 else "={:.2f}".format(p) if p >= 0.01 else "={:.3f}".format(p)


def hhmm(h):
    h = h % 24
    return "%02d:%02d" % (int(h), int(round(60 * (h - int(h)))))


# ----------------------------------------------------------------- tuning on the validation garages
def grid():
    G = {"TA": [dict(dep_naive=d) for d in (28.0, 28.5, 29.0, 29.5, 30.0, 30.5, 31.0, 31.5, 32.0)]}
    G["HIST"] = [dict(qE=e, qD=q) for e in (0.5, 0.9, 0.98, 0.99) for q in (0.005, 0.02, 0.1, 0.5)]
    G["ML"] = [dict(qE=e, qD=q) for e in (0.5, 0.9, 0.98) for q in (0.02, 0.1, 0.5)]  # trained quantiles only
    return G


def vname(g, st, par):
    if st == "TA":
        return f"val_g{g}_TA_dep{par['dep_naive']}"
    return f"val_g{g}_{st}_qE{par['qE']}_qD{par['qD']}"


def tune():
    U0 = np.mean([J(f"val_g{g}_UNC")["unserved_kWh"] for g in VAL]); I0 = np.mean([after(f"val_g{g}_UNC") for g in VAL])
    rows = []; ch = {"U": {}, "B": {}}
    for st, pars in grid().items():
        best = {"U": (np.inf, None), "B": (np.inf, None)}
        for par in pars:
            u = np.mean([J(vname(g, st, par))["unserved_kWh"] for g in VAL])
            i = np.mean([after(vname(g, st, par)) for g in VAL])
            sc = {"U": u, "B": u / U0 + i / I0}
            rows.append(dict(strategy=st, **par, U_mean=u, In_after_mean=i, score_B=sc["B"]))
            for r in sc:
                if sc[r] < best[r][0] - 1e-12:
                    best[r] = (sc[r], par)
        for r in best:
            ch[r][st] = best[r][1]
    pd.DataFrame(rows).to_csv(R("results", "v2", "tuning_validation.csv"), index=False)
    json.dump(ch, open(R("results", "v2", "tuning_choice.json"), "w"), indent=1)
    print(json.dumps(ch, indent=1)); print("UNC val: U %.1f, In %.1f" % (U0, I0))
    return ch


def tname(g, st, par):
    tag = "_".join(f"{k}{v}" for k, v in sorted(par.items()))
    return f"tun_g{g}_{st}_{tag}"


# ----------------------------------------------------------------- macros
def macros():
    out = []
    # determinism: the re-run main cases reproduce the published runs
    dmax = 0.0
    for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
        a, b = J(f"main_MIX_{s}"), J(f"main_MIX_{s}", OLD)
        if a and b:
            for k in ("unserved_kWh", "In_lv_max_A", "Sdt_max_pu", "TDD_week_p95_max", "ageing_h_per_yr"):
                dmax = max(dmax, abs(a[k] - b[k]) / max(abs(b[k]), 1e-9))
    put("WrReproMaxRel", 100 * dmax, "{:.2g}")
    print("re-run vs published: max relative difference %.2e" % dmax)

    # ---- (R3/#9) shortfall counted once and vehicle-mornings below a target SOC
    S6 = ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE")
    for s in S6 + ("VF", "TIMER", "RAND"):
        r = J(f"main_MIX_{s}")
        if r:
            put(f"WrMainND{s}", r["ND_kWh"]); put(f"WrMainUns{s}", r["unserved_kWh"])
            put(f"WrMainSocN{s}", r["mornings_soc90"]); put(f"WrMainSocE{s}", r["mornings_soc80"])
            put(f"WrMainSocMin{s}", 100 * r["soc_dep_min"])
            out.append(dict(group="main", strategy=s, U=r["unserved_kWh"], ND=r["ND_kWh"], m90=r["mornings_soc90"], m80=r["mornings_soc80"]))
    rep = {s: [J(f"rep_g{g}_{s}") for g in REP] for s in S6}
    if all(all(v) for v in rep.values()):
        ND = {s: np.array([r["ND_kWh"] for r in rep[s]]) for s in S6}
        U = {s: np.array([r["unserved_kWh"] for r in rep[s]]) for s in S6}
        m80 = {s: np.array([r["mornings_soc80"] for r in rep[s]]) for s in S6}
        m90 = {s: np.array([r["mornings_soc90"] for r in rep[s]]) for s in S6}
        for s in S6:
            put(f"WrRepND{s}", ND[s].mean()); put(f"WrRepSocE{s}", m80[s].mean(), "{:.1f}"); put(f"WrRepSocN{s}", m90[s].mean())
            put(f"WrRepMult{s}", U[s].sum() / max(ND[s].sum(), 1e-9), "{:.1f}")
        for b in ("TA", "HIST"):
            c, lo, hi = boot_cut(ND["ML"], ND[b]); put(f"WrRepNDCut{b}", c); put(f"WrRepNDCut{b}Lo", lo); put(f"WrRepNDCut{b}Hi", hi)
            put(f"WrRepNDP{b}", ptex(pval(ND["ML"], ND[b]))); put(f"WrRepNDNlt{b}", str(int((ND["ML"] < ND[b]).sum())))
            c, lo, hi = boot_cut(m80["ML"], m80[b]); put(f"WrRepSocECut{b}", c); put(f"WrRepSocECut{b}Lo", lo); put(f"WrRepSocECut{b}Hi", hi)
            put(f"WrRepSocEP{b}", ptex(pval(m80["ML"], m80[b])))
            c, lo, hi = boot_cut(U["ML"], U[b]); put(f"WrRepUCut{b}", c)
        put("WrRepMultMin", min(U[s].sum() / ND[s].sum() for s in S6), "{:.1f}"); put("WrRepMultMax", max(U[s].sum() / ND[s].sum() for s in S6), "{:.1f}")
        for s in S6:
            out.append(dict(group="rep_mean", strategy=s, U=U[s].mean(), ND=ND[s].mean(), m90=m90[s].mean(), m80=m80[s].mean()))

    # ---- (#3) tuning on the validation garages, evaluated on the replicates and the case-study garage
    chp = R("results", "v2", "tuning_choice.json")
    if os.path.exists(chp):
        ch = json.load(open(chp))
        tv = pd.read_csv(R("results", "v2", "tuning_validation.csv"))
        put("WrValN", str(len(VAL))); put("WrValRuns", str(len(tv) * len(VAL) + len(VAL)))
        for rule, c in ch.items():
            put(f"WrTun{rule}TAdep", hhmm(c["TA"]["dep_naive"]))
            for st in ("HIST", "ML"):
                put(f"WrTun{rule}{st}qE", "{:g}".format(c[st]["qE"])); put(f"WrTun{rule}{st}qD", "{:g}".format(c[st]["qD"]))
            T = {}
            for st in ("TA", "HIST", "ML"):
                T[st] = [J(tname(g, st, c[st])) for g in REP]
            T["UNC"] = rep["UNC"]
            if not all(all(v) for v in T.values()):
                print("tuned runs missing for rule", rule); continue
            Ut = {s: np.array([r["unserved_kWh"] for r in T[s]]) for s in T}
            NDt = {s: np.array([r["ND_kWh"] for r in T[s]]) for s in T}
            It = {s: np.array([after(r["name"]) for r in T[s]]) for s in T}
            Ia = {s: np.array([r["In_lv_max_A"] for r in T[s]]) for s in T}
            for s in ("TA", "HIST", "ML"):
                put(f"WrTun{rule}{s}Uns", Ut[s].mean()); put(f"WrTun{rule}{s}ND", NDt[s].mean())
                put(f"WrTun{rule}{s}In", (100 * (1 - Ia[s] / Ia["UNC"])).mean())
                put(f"WrTun{rule}{s}InW", (100 * (1 - It[s] / It["UNC"])).mean())
                out.append(dict(group=f"tuned_{rule}", strategy=s, U=Ut[s].mean(), ND=NDt[s].mean(),
                                In_red=(100 * (1 - Ia[s] / Ia["UNC"])).mean()))
            for b in ("TA", "HIST"):
                cc, lo, hi = boot_cut(Ut["ML"], Ut[b])
                put(f"WrTun{rule}Cut{b}", cc); put(f"WrTun{rule}Cut{b}Lo", lo); put(f"WrTun{rule}Cut{b}Hi", hi)
                put(f"WrTun{rule}P{b}", ptex(pval(Ut["ML"], Ut[b]))); put(f"WrTun{rule}Nlt{b}", str(int((Ut["ML"] < Ut[b]).sum())))
                put(f"WrTun{rule}InNlt{b}", str(int((Ia["ML"] < Ia[b]).sum())))
                put(f"WrTun{rule}InP{b}", ptex(pval(Ia["ML"], Ia[b])))
            # case-study garage
            for s in ("TA", "HIST", "ML"):
                r = J(tname(0, s, c[s]))
                if r:
                    put(f"WrTun{rule}{s}Main", r["unserved_kWh"])
    # ---- (revision 2, #7) trade-off fronts on the replicates: every planner at all of its settings that were
    # run on the replicates (default + tuned), compared at equal unserved energy and at equal neutral cut
    TC = json.load(open(R("results", "v2", "tuning_choice.json")))
    FR = {s: ["rep_g{g}_" + s] for s in ("TA", "HIST", "ML")}
    for s in FR:                                 # every distinct tuned setting (both rules)
        for c in {json.dumps(TC[rule][s], sort_keys=True) for rule in TC}:
            c = json.loads(c)
            FR[s].append(f"tun_g{{g}}_TA_dep_naive{c['dep_naive']}" if s == "TA"
                         else f"tun_g{{g}}_{s}_qD{c['qD']}_qE{c['qE']}")
    if all(J(f.format(g=g)) for l in FR.values() for f in l for g in REP):
        Iu = np.array([J(f"rep_g{g}_UNC")["In_lv_max_A"] for g in REP])
        F = {}
        for s, l in FR.items():
            pts = []
            for f in l:
                r = [J(f.format(g=g)) for g in REP]
                pts.append((np.mean([x["unserved_kWh"] for x in r]),
                            np.mean(100 * (1 - np.array([x["In_lv_max_A"] for x in r]) / Iu))))
            F[s] = sorted(pts)
        u0 = F["HIST"][0][0]                     # unserved energy of the tuned statistical planner
        put("WrFrontU", u0)
        for s in F:
            put(f"WrFrontCut{s}", np.interp(u0, *zip(*F[s])), "{:.0f}")
        c0 = F["HIST"][-1][1]                    # neutral cut of the default statistical planner
        put("WrFrontC", c0)
        Uc = {}
        for s in F:
            byc = sorted((c, u) for u, c in F[s])
            Uc[s] = float(np.interp(c0, *zip(*byc)))
            put(f"WrFrontUns{s}", Uc[s])
        put("WrFrontUcutHIST", 100 * (1 - Uc["ML"] / Uc["HIST"]))
        put("WrFrontUcutTA", 100 * (1 - Uc["ML"] / Uc["TA"]))
    # ---- (revision 2, #6) IEEE 519 with the PCC at the DT LV bus (run_v2.py dtbus)
    DB = {(c, s): J(f"dtbus_{c}_{s}", OLD) for c in ("MIX", "A", "B") for s in ("UNC", "TOU", "TA", "ML")}
    if all(DB.values()):
        g = lambda c, s, k: DB[(c, s)][k]
        put("WrDtIL", g("MIX", "UNC", "dtbus_IL_A")); put("WrDtIsc", g("MIX", "UNC", "dtbus_Isc_A"))
        put("WrDtIscIL", g("MIX", "UNC", "dtbus_IscIL")); put("WrDtLim", g("MIX", "UNC", "dtbus_TDD_lim"))
        put("WrDtIthreeLim", g("MIX", "UNC", "dtbus_I3_lim"))
        for c in ("MIX", "A", "B"):
            cc = c.replace("MIX", "Mix")
            put(f"WrDt{cc}TDD", g(c, "UNC", "dtbus_TDD_week_p95_max"), "{:.1f}")
            put(f"WrDt{cc}Ithree", g(c, "UNC", "dtbus_I3_week_p95_max"), "{:.1f}")
            put(f"WrDt{cc}IthreeOver", 100 * (g(c, "UNC", "dtbus_I3_week_p95_max") / g(c, "UNC", "dtbus_I3_lim") - 1))
            v = [g(c, s, "dtbus_TDD_week_p95_max") for s in ("UNC", "TOU", "TA", "ML")]
            put(f"WrDt{cc}TDDlo", min(v), "{:.1f}"); put(f"WrDt{cc}TDDhi", max(v), "{:.1f}")
            v = [g(c, s, "dtbus_I3_week_p95_max") for s in ("UNC", "TOU", "TA", "ML")]
            put(f"WrDt{cc}Ithreelo", min(v), "{:.1f}"); put(f"WrDt{cc}Ithreehi", max(v), "{:.1f}")
            put(f"WrDt{cc}NokTDD", str(sum(g(c, s, "dtbus_TDD_ok") for s in ("UNC", "TOU", "TA", "ML"))))
            put(f"WrDt{cc}NokIthree", str(sum(g(c, s, "dtbus_I3_ok") for s in ("UNC", "TOU", "TA", "ML"))))
    # ---- (revision 2) LP approximations: 28 tangents, and planners that know tonight's other load (run_v2 approx)
    base = lambda g, s: J(f"main_MIX_{s}", OLD) if g == 0 else J(f"rep_g{g}_{s}")
    GA = [0, 201, 202, 203, 204, 205]
    for tag, mac in (("tan28", "Tan"), ("bgp", "Bg")):
        A = [(J(f"apx_{tag}_g{g}_{s}", OLD), base(g, s)) for g in GA for s in ("TA", "ML")]
        if all(a and b for a, b in A):
            dU = [abs(a["unserved_kWh"] - b["unserved_kWh"]) / b["unserved_kWh"] * 100 for a, b in A]
            dI = [abs(a["In_lv_max_A"] - b["In_lv_max_A"]) / b["In_lv_max_A"] * 100 for a, b in A]
            dS = [abs(a["Sdt_max_pu"] - b["Sdt_max_pu"]) * 100 for a, b in A]
            put(f"WrApx{mac}dU", np.mean(dU), "{:.1f}"); put(f"WrApx{mac}dUmax", max(dU), "{:.1f}")
            put(f"WrApx{mac}dI", np.mean(dI), "{:.1f}"); put(f"WrApx{mac}dImax", max(dI), "{:.1f}")
            put(f"WrApx{mac}dSmax", max(dS), "{:.2f}")
            put("WrApxN", str(len(GA)))
    # ---- (revision 2, #2) ablation of the physics-informed parts (ml_ablation.py)
    ab = R("results", "v2", "ml", "taskA_ablation.csv")
    if os.path.exists(ab):
        a = pd.read_csv(ab)
        t = a[a.scenario == "test"].set_index("model")
        for k in ("plain", "mono", "struct", "PI"):
            put(f"WrAb{k.capitalize()}MAE", t.MAE[k], "{:.3f}"); put(f"WrAb{k.capitalize()}Deep", t.MAE_deep[k], "{:.3f}")
        s = a[~a.scenario.isin(["test", "none"])].pivot(index="scenario", columns="model", values="MAE")
        put("WrAbRestPlain", s.loc["restday", "plain"], "{:.2f}"); put("WrAbRestPI", s.loc["restday", "PI"], "{:.2f}")
        put("WrAbShN", str(len(s))); put("WrAbNPIbetter", str(int((s["PI"] < s["plain"]).sum())))
        put("WrAbNStructbetter", str(int((s["struct"] < s["plain"]).sum())))
    # ---- (#6) censored (metered) history
    acc = R("results", "v2", "ml", "taskA_meter_accuracy.csv")
    if os.path.exists(acc):
        a = pd.read_csv(acc)
        g = lambda m, al, k: float(a[(a.model == m) & (a.alpha == al)][k].iloc[0])
        put("WrMeterCov", 100 * g("meter", 0.9, "coverage")); put("WrOracleCov", 100 * g("oracle", 0.9, "coverage"))
        put("WrMeterMAE", g("meter", 0.5, "MAE"), "{:.2f}"); put("WrOracleMAE", g("oracle", 0.5, "MAE"), "{:.2f}")
        put("WrMeterCensTrain", 100 * g("meter", 0.5, "share_censored_train"), "{:.1f}")
    O = {s: [J(f"onl_g{g}_{s}") for g in REP] for s in ("MLO", "MLM", "HISTM")}
    if all(all(v) for v in O.values()) and all(rep["ML"]):
        Uo = {s: np.array([r["unserved_kWh"] for r in O[s]]) for s in O}
        Uo.update({s: np.array([r["unserved_kWh"] for r in rep[s]]) for s in ("ML", "HIST", "TA", "UNC")})
        Io = {s: np.array([r["In_lv_max_A"] for r in O[s]]) for s in O}
        Io.update({s: np.array([r["In_lv_max_A"] for r in rep[s]]) for s in ("ML", "HIST", "TA", "UNC")})
        NDo = {s: np.array([r["ND_kWh"] for r in O[s]]) for s in O}
        for s in ("MLO", "MLM", "HISTM"):
            put(f"WrOnl{s}Uns", Uo[s].mean()); put(f"WrOnl{s}ND", NDo[s].mean())
            put(f"WrOnl{s}In", (100 * (1 - Io[s] / Io["UNC"])).mean())
            put(f"WrOnl{s}Cens", 100 * np.mean([r["nights_unserved"] for r in O[s]]) / (10 * 365), "{:.1f}")
            out.append(dict(group="online", strategy=s, U=Uo[s].mean(), ND=NDo[s].mean(), In_red=(100 * (1 - Io[s] / Io["UNC"])).mean()))
        put("WrCensBias", 100 * (Uo["MLM"].sum() / Uo["MLO"].sum() - 1)); put("WrCensBiasP", ptex(pval(Uo["MLM"], Uo["MLO"])))
        for b in ("TA", "HISTM", "HIST"):
            cc, lo, hi = boot_cut(Uo["MLM"], Uo[b]); bb = b.replace("HISTM", "HISTm")
            put(f"WrMLMCut{bb}", cc); put(f"WrMLMCut{bb}Lo", lo); put(f"WrMLMCut{bb}Hi", hi)
            put(f"WrMLMP{bb}", ptex(pval(Uo["MLM"], Uo[b]))); put(f"WrMLMNlt{bb}", str(int((Uo["MLM"] < Uo[b]).sum())))
        cc, lo, hi = boot_cut(Uo["MLO"], Uo["ML"]); put("WrMLOvsML", cc)
        for s in ("MLO", "MLM", "HISTM"):
            r = J(f"onl_g0_{s}")
            if r:
                put(f"WrOnl{s}Main", r["unserved_kWh"])
    # ---- (#8) phase-angle diversity between diode-bridge chargers
    dv = R("results", "v2", "charger_diversity.csv")
    if os.path.exists(dv):
        d = pd.read_csv(dv)
        put("WrDivRThreeDegLo", d.r3_deg.quantile(0.05)); put("WrDivRThreeDegHi", d.r3_deg.quantile(0.95))
        put("WrDivRThreeMagLo", d.r3_mag.quantile(0.05), "{:.2f}"); put("WrDivRThreeMagHi", d.r3_mag.quantile(0.95), "{:.2f}")
        put("WrDivRThreeMagMed", d.r3_mag.median(), "{:.2f}")
        Z = np.load(R("results", "v2", "charger_diversity.npz"))
        for h in (3, 5, 9):
            u = Z["r"][:, h - 1] / np.abs(Z["r"][:, h - 1]); put("WrDivMRL" + {3: "Three", 5: "Five", 9: "Nine"}[h], abs(u.mean()), "{:.2f}")
    for case in ("MIX", "A"):
        base = {s: J(f"main_{case}_{s}") for s in ("UNC", "TA", "ML")}
        if not all(base.values()):
            continue
        for var, pre in (("full", "hdiv"), ("ang", "hdivang")):
            H = {s: [J(f"{pre}{sd}_{case}_{s}") for sd in range(1, 6)] for s in ("UNC", "TA", "ML")}
            if not all(all(v) for v in H.values()):
                continue
            tag = case.replace("MIX", "Mix") + var.capitalize()
            for k, lab, f in (("TDD_week_p95_max", "TDD", "{:.0f}"), ("In_lv_max_A", "In", "{:.1f}"), ("I3_week_p95_max", "Ithree", "{:.0f}")):
                x = np.array([r[k] for r in H["UNC"]])
                put(f"WrDiv{tag}{lab}", x.mean(), f); put(f"WrDiv{tag}{lab}Lo", x.min(), f); put(f"WrDiv{tag}{lab}Hi", x.max(), f)
                put(f"WrDiv{case.replace('MIX', 'Mix')}{lab}Base", base["UNC"][k], f)
            put(f"WrDiv{tag}TDDratio", np.mean([r["TDD_week_p95_max"] / r["TDD_lim"] for r in H["UNC"]]), "{:.1f}")
            put(f"WrDiv{case.replace('MIX', 'Mix')}TDDratioBase", base["UNC"]["TDD_week_p95_max"] / base["UNC"]["TDD_lim"], "{:.1f}")
            put(f"WrDiv{tag}Ok", str(sum(r["TDD_ok"] for r in H["UNC"])))
            red = [100 * (1 - m["In_lv_max_A"] / u["In_lv_max_A"]) for m, u in zip(H["ML"], H["UNC"])]
            put(f"WrDiv{tag}MLInRed", np.mean(red)); put(f"WrDiv{tag}MLInRedLo", min(red)); put(f"WrDiv{tag}MLInRedHi", max(red))
            put(f"WrDiv{case.replace('MIX', 'Mix')}MLInRedBase", 100 * (1 - base["ML"]["In_lv_max_A"] / base["UNC"]["In_lv_max_A"]))
            for r in H["UNC"]:
                out.append(dict(group=f"hdiv_{case}_{var}", strategy="UNC", TDD=r["TDD_week_p95_max"], In=r["In_lv_max_A"]))
    with open(R("paper", "numbers_r2.tex"), "w", encoding="utf8") as f:
        f.write("% AUTO-GENERATED by code/analyse_r2.py (revision analyses)\n")
        for k in sorted(M):
            f.write("\\newcommand{\\%s}{%s}\n" % (k, M[k]))
    pd.DataFrame(out).to_csv(R("results", "v2", "r2_summary.csv"), index=False)
    print(len(M), "macros")


if __name__ == "__main__":
    {"tune": tune, "macros": macros}[sys.argv[1]]()
