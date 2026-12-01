"""Macros and tables of the generalisation studies (called by macros_v2.py).

Replication (50 garages), diverse garages, behaviour shift, ensemble of feeder reconstructions, other feeders.
Confidence intervals: percentile bootstrap over garages (10 000 resamples, fixed seed). Tests: two-sided Wilcoxon
signed-rank test on the paired garages."""
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

REP = range(201, 226)
DIV = range(301, 313)
SHG = range(401, 405)
SHLAB = {"early": "Plug-out 1.5\\,h earlier", "irregular": "Day-to-day variation doubled", "aged": "LA SOH 0.40--0.60",
         "roadtest": "Usable LA capacity 10--36\\,Ah", "socnoise": "SOC-estimate error doubled", "light": "Shallow use (mean DoD 0.5)",
         "regime": "Working hours change mid-year", "restday": "Weekly rest day"}


def boot(f, n, B=10000, seed=1):
    rs = np.random.default_rng(seed)
    x = [f(rs.integers(0, n, n)) for _ in range(B)]
    return np.percentile(x, [2.5, 97.5])


def pval(p):
    if p < 0.001:
        e = int(np.floor(np.log10(p)))
        return "<10^{%d}" % (e + 1)
    return "=%.3f" % p


def rg(fm, a, b):
    """Range as text; "to" when a value is negative."""
    x, y = fm.format(a), fm.format(b)
    return f"${x}$ to {y}" if x.startswith("-") else f"{x}--{y}"


def paired(put, runs, pre, ids, strats, tag):
    """Statistics of ML against the other strategies over paired garages. Returns the dict of arrays or None."""
    rr = {s: [runs.get(f"{pre}{g}_{s}") for g in ids] for s in strats}
    if not all(all(v) for v in rr.values()):
        return None
    n = len(list(ids))
    uns = {s: np.array([r["unserved_kWh"] for r in rr[s]]) for s in strats}
    inn = {s: np.array([r["In_lv_max_A"] for r in rr[s]]) for s in strats}
    need = np.array([r["E_need_MWh"] for r in rr["UNC"]]).sum() * 1e3
    put(f"Wv{tag}N", str(n))
    for s in strats:
        put(f"Wv{tag}{s}Uns", uns[s].mean(), "{:.0f}")
        put(f"Wv{tag}{s}UnsPct", 100 * uns[s].sum() / need, "{:.2f}")
        if s != "UNC":
            x = 100 * (1 - inn[s] / inn["UNC"])
            put(f"Wv{tag}{s}InMean", x.mean(), "{:.0f}")
            put(f"Wv{tag}{s}InSd", x.std(ddof=1), "{:.0f}")
            lo, hi = boot(lambda i: x[i].mean(), n)
            put(f"Wv{tag}{s}InLo", lo, "{:.0f}"); put(f"Wv{tag}{s}InHi", hi, "{:.0f}")
            put(f"Wv{tag}{s}InMin", x.min(), "{:.0f}"); put(f"Wv{tag}{s}InMax", x.max(), "{:.0f}")
            put(f"Wv{tag}{s}InNeg", str(int((x <= 0).sum())))
    for o in ("TA", "HIST"):
        if o not in strats:
            continue
        put(f"Wv{tag}Cut{o}", 100 * (1 - uns["ML"].sum() / uns[o].sum()), "{:.0f}")
        lo, hi = boot(lambda i: 100 * (1 - uns["ML"][i].sum() / uns[o][i].sum()), n)
        put(f"Wv{tag}Cut{o}Lo", lo, "{:.0f}"); put(f"Wv{tag}Cut{o}Hi", hi, "{:.0f}")
        c = 100 * (1 - uns["ML"] / uns[o])
        put(f"Wv{tag}Cut{o}Min", c.min(), "{:.0f}"); put(f"Wv{tag}Cut{o}Max", c.max(), "{:.0f}")
        put(f"Wv{tag}NMLlt{o}", str(int((uns["ML"] < uns[o]).sum())))
        put(f"Wv{tag}P{o}", pval(wilcoxon(uns["ML"], uns[o]).pvalue))
        put(f"Wv{tag}NInMLlt{o}", str(int((inn["ML"] < inn[o]).sum())))
        put(f"Wv{tag}PIn{o}", pval(wilcoxon(inn["ML"], inn[o]).pvalue))
        d = uns[o] - uns["ML"]
        put(f"Wv{tag}Gain{o}Pct", 100 * d.sum() / need, "{:.2f}")
    if "TOU" in strats:
        put(f"Wv{tag}NMLltTOU", str(int((uns["ML"] < uns["TOU"]).sum())))
    return dict(uns=uns, inn=inn, rr=rr, need=need)


def add(put, runs, R):
    os.makedirs(R("paper"), exist_ok=True)
    paired(put, runs, "rep_g", REP, ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"), "Rep")
    # the same statistics on the first ten garages only (the replication of the previous version)
    paired(put, runs, "rep_g", range(201, 211), ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"), "RepTen")
    d = paired(put, runs, "div_g", DIV, ("UNC", "TA", "HIST", "ML"), "Div")
    if d:
        n = np.array([r["n_veh"] for r in d["rr"]["UNC"]]); nB = np.array([r["n_B"] for r in d["rr"]["UNC"]])
        put("WvDivNmin", str(n.min())); put("WvDivNmax", str(n.max()))
        put("WvDivLiMin", 100 * (nB / n).min(), "{:.0f}"); put("WvDivLiMax", 100 * (nB / n).max(), "{:.0f}")
        ok = [not r["TDD_ok"] for r, b, k in zip(d["rr"]["UNC"], nB, n) if b < k]
        put("WvDivTDDfail", str(sum(ok))); put("WvDivTDDn", str(len(ok)))
        rr_ = [(r["TDD_ok"], int(k - b), int(b), int(k)) for r, b, k in zip(d["rr"]["UNC"], nB, n)]
        put("WvDivOkAmax", str(max(a for o, a, b, k in rr_ if o))); put("WvDivFailLiMax", 100 * max(b / k for o, a, b, k in rr_ if not o), "{:.0f}")
    # ------------------------------------------------------------ behaviour shift
    rows = []
    p = R("results", "v2", "ml", "taskA_shift.csv")
    fs = pd.read_csv(p) if os.path.exists(p) else None
    for sc in SHLAB:
        rr = {s: [runs.get(f"shift_{sc}_g{g}_{s}") for g in SHG] for s in ("UNC", "TA", "HIST", "ML", "MLDR")}
        if not all(all(v) for v in rr.values()) or fs is None or sc not in set(fs.scenario):
            continue
        u = {s: np.array([r["unserved_kWh"] for r in rr[s]]) for s in rr}
        need = np.mean([r["E_need_MWh"] for r in rr["UNC"]]) * 1e3
        I = {s: np.array([r["In_lv_max_A"] for r in rr[s]]) for s in rr}
        f = fs[fs.scenario == sc].set_index(["training", "model"])
        rows.append(dict(sc=sc, **{s: 100 * u[s].mean() / need for s in u}, cutTA=100 * (1 - u["ML"].sum() / u["TA"].sum()),
                         cutHIST=100 * (1 - u["ML"].sum() / u["HIST"].sum()), nTA=int((u["ML"] < u["TA"]).sum()),
                         nHIST=int((u["ML"] < u["HIST"]).sum()), nDR=int((u["MLDR"] < u["HIST"]).sum()),
                         cutDR=100 * (1 - u["MLDR"].sum() / u["HIST"].sum()), redInDR=100 * np.mean(1 - I["MLDR"] / I["UNC"]), redIn=100 * np.mean(1 - I["ML"] / I["UNC"]),
                         phys=f.loc[("-", "Physics (nameplate)"), "MAE"], mean7=f.loc[("-", "Mean-7"), "MAE"],
                         lr=f.loc[("nominal", "Linear regression"), "MAE"], pi=f.loc[("nominal", "PI-XGBoost"), "MAE"],
                         dr=f.loc[("DR", "PI-XGBoost"), "MAE"], cE=f.loc[("nominal", "quantiles"), "covE90"],
                         cD=f.loc[("nominal", "quantiles"), "covD10"], cEdr=f.loc[("DR", "quantiles"), "covE90"],
                         cDdr=f.loc[("DR", "quantiles"), "covD10"]))
    if rows:
        S = pd.DataFrame(rows).set_index("sc")
        nom = fs[fs.scenario == "none"].set_index(["training", "model"])
        put("WvShN", str(len(S))); put("WvShG", str(len(list(SHG))))
        put("WvShNwinTA", str(int((S.cutTA > 0).sum()))); put("WvShNwinHIST", str(int((S.cutHIST > 0).sum())))
        put("WvShNwinDR", str(int((S.cutDR > 0).sum()))); put("WvShCutDRmin", S.cutDR.min(), "{:.0f}"); put("WvShCutDRmax", S.cutDR.max(), "{:.0f}")
        put("WvShInDRMin", S.redInDR.min(), "{:.0f}"); put("WvShInDRMax", S.redInDR.max(), "{:.0f}")
        put("WvShCutHISTmin", S.cutHIST.min(), "{:.0f}"); put("WvShCutHISTmax", S.cutHIST.max(), "{:.0f}")
        put("WvShCutTAmin", S.cutTA.min(), "{:.0f}"); put("WvShCutTAmax", S.cutTA.max(), "{:.0f}")
        put("WvShInMin", S.redIn.min(), "{:.0f}"); put("WvShInMax", S.redIn.max(), "{:.0f}")
        put("WvShNomMAE", nom.loc[("nominal", "PI-XGBoost"), "MAE"], "{:.3f}")
        put("WvShNomDR", nom.loc[("DR", "PI-XGBoost"), "MAE"], "{:.3f}")
        put("WvShNomMean", nom.loc[("-", "Mean-7"), "MAE"], "{:.3f}")
        put("WvShPImin", S.pi.min(), "{:.3f}"); put("WvShPImax", S.pi.max(), "{:.3f}")
        put("WvShNpiBeatsMean", str(int((S.pi < S.mean7).sum()))); put("WvShNdrBeatsMean", str(int((S.dr < S.mean7).sum())))
        put("WvShNdrBeatsPI", str(int((S.dr < S.pi).sum()))); put("WvShNlrBeatsPI", str(int((S.lr < S.pi).sum())))
        put("WvShCEmin", 100 * S.cE.min(), "{:.0f}"); put("WvShCEmax", 100 * S.cE.max(), "{:.0f}")
        put("WvShCDmin", 100 * S.cD.min(), "{:.0f}"); put("WvShCDmax", 100 * S.cD.max(), "{:.0f}")
        put("WvShCEdrMin", 100 * S.cEdr.min(), "{:.0f}"); put("WvShCEdrMax", 100 * S.cEdr.max(), "{:.0f}")
        put("WvShCDdrMin", 100 * S.cDdr.min(), "{:.0f}"); put("WvShCDdrMax", 100 * S.cDdr.max(), "{:.0f}")
        for sc in S.index:
            t = sc.capitalize()
            for k, fm in (("UNC", "{:.2f}"), ("TA", "{:.2f}"), ("HIST", "{:.2f}"), ("ML", "{:.2f}"), ("MLDR", "{:.2f}"), ("cutDR", "{:.0f}"), ("cutTA", "{:.0f}"), ("cutHIST", "{:.0f}"),
                          ("pi", "{:.3f}"), ("mean7", "{:.3f}"), ("dr", "{:.3f}"), ("phys", "{:.3f}"), ("redIn", "{:.0f}")):
                put(f"WvSh{t}{k.replace('7', '')}", S.loc[sc, k], fm)
            for k in ("cE", "cD", "cEdr", "cDdr"):
                put(f"WvSh{t}{k}", 100 * S.loc[sc, k], "{:.0f}")
            for k in ("nTA", "nHIST", "nDR"):
                put(f"WvSh{t}{k}", str(S.loc[sc, k]))
        with open(R("paper", "tab_shift.tex"), "w", encoding="utf8") as f:
            f.write("% AUTO-GENERATED by code/generalise_analysis.py\n\\begin{tabular}{@{}lrrrrrrrrrrrrr@{}}\n\\toprule\n"
                    " & \\multicolumn{5}{c}{MAE of the energy forecast (kWh)} & \\multicolumn{2}{c}{Coverage (\\%)} & "
                    "\\multicolumn{5}{c}{Unserved (\\% of need)} & ML$<$\\\\\n"
                    "Scenario & Phys. & Mean-7 & LR & PI & PI-DR & $q_E$ & $q_D$ & UNC & TA & HIST & ML & ML-DR & HIST\\\\\n\\midrule\n")
            for sc in S.index:
                r = S.loc[sc]; m = min(r.phys, r.mean7, r.lr, r.pi, r.dr)
                b = lambda x: ("\\textbf{%.3f}" if x == m else "%.3f") % x
                f.write(f"{SHLAB[sc]} & {b(r.phys)} & {b(r.mean7)} & {b(r.lr)} & {b(r.pi)} & {b(r.dr)} & {100*r.cE:.0f} & {100*r.cD:.0f} & "
                        f"{r.UNC:.2f} & {r.TA:.2f} & {r.HIST:.2f} & {r.ML:.2f} & {r.MLDR:.2f} & {int(r.nHIST)}/{len(list(SHG))}\\\\\n")
            f.write("\\bottomrule\n\\end{tabular}\n")
    # ------------------------------------------------------------ ensemble of reconstructions
    gi = R("results", "v2", "generalise_inputs.json")
    if os.path.exists(gi):
        G = json.load(open(gi))
        c = G["convergence"]
        put("WvConvDistMat", c["403"]["dist_to_osm_m"], "{:.0f}"); put("WvConvNMat", str(c["403"]["n_feeders"]))
        put("WvConvMedMat", c["403"]["median_pole_dist_m"], "{:.0f}")
        put("WvConvDistFat", c["407"]["dist_to_osm_m"], "{:.0f}"); put("WvConvDistShi", c["409"]["dist_to_osm_m"], "{:.0f}")
        kw = json.load(open(R("data", "ensemble", "ensemble.json")))
        N = len(kw)
        ok = all(runs.get(f"ens{i:02d}_{s}") for i in range(N) for s in ("NOEV", "UNC", "ML"))
        if ok:
            q = lambda i, s: runs[f"ens{i:02d}_{s}"]
            rows = []
            for i in range(N):
                b, u, m = (q(i, s) for s in ("NOEV", "UNC", "ML"))
                rows.append(dict(route=G["ensemble"][i]["route_km"] * kw[i]["route_factor"], dist=G["ensemble"][i]["garage_dist_m"],
                                 loss=G["ensemble"][i]["tech_loss_pct"], Vmv=b["Vmv_min_pu"],
                                 dVmv=11000 * (b["Vmv_min_pu"] - u["Vmv_min_pu"]), dLoss=1000 * (u["Ploss_MWh"] - b["Ploss_MWh"]),
                                 dLossPct=100 * (u["Ploss_MWh"] / b["Ploss_MWh"] - 1),
                                 dVg=100 * (b["Vgar_min_pu"] - u["Vgar_min_pu"]), Vg=u["Vgar_min_pu"], VUF=u["VUF_max_pct"], In=u["In_lv_max_A"],
                                 Sdt=100 * u["Sdt_max_pu"], redIn=100 * (1 - m["In_lv_max_A"] / u["In_lv_max_A"]),
                                 redVUF=100 * (1 - m["VUF_max_pct"] / u["VUF_max_pct"]),
                                 redVd=100 * (1 - (b["Vgar_min_pu"] - m["Vgar_min_pu"]) / (b["Vgar_min_pu"] - u["Vgar_min_pu"])),
                                 redLV=100 * (1 - m["Plv_loss_kWh"] / u["Plv_loss_kWh"]),
                                 unsML=m["unserved_kWh"],
                                 lv=kw[i]["lv_len_m"], vsub=kw[i]["Vsub_pu"], unb=max(kw[i]["lv_unbalance"]) - min(kw[i]["lv_unbalance"])))
            E = pd.DataFrame(rows)
            E.to_csv(R("results", "v2", "ensemble_summary.csv"), index=False)
            put("WvEnsN", str(N))
            FM = dict(route="{:.1f}", dist="{:.0f}", loss="{:.2f}", Vmv="{:.3f}", dVmv="{:.1f}", dLoss="{:.0f}", dLossPct="{:.2f}", dVg="{:.2f}",
                      Vg="{:.3f}", VUF="{:.2f}", In="{:.1f}", Sdt="{:.1f}", redIn="{:.0f}", redVUF="{:.0f}", redVd="{:.0f}", redLV="{:.0f}",
                      unsML="{:.0f}")
            for k, fm in FM.items():
                for a, v in (("Med", E[k].median()), ("Lo", E[k].quantile(0.05)), ("Hi", E[k].quantile(0.95)), ("Min", E[k].min()), ("Max", E[k].max())):
                    put(f"WvEns{k}{a}", v, fm)
            put("WvEnsRhoVg", spearmanr(E.lv, E.dVg).statistic, "{:.2f}")
            put("WvEnsRhoVmv", spearmanr(E.dist, E.dVmv).statistic, "{:.2f}")
            put("WvEnsVmvFive", str(int((E.Vmv < 0.95).sum()))); put("WvEnsNInPos", str(int((E.redIn > 0).sum())))
            put("WvEnsNVg", str(int((E.Vg >= 0.9).sum())))
            lab = [("loss", "Technical loss without garage (\\%)"), ("Vmv", "Lowest 11\\,kV voltage without garage (pu)"),
                   ("dVmv", "11\\,kV voltage change, UNC (V)"), ("dLoss", "Added feeder loss, UNC (kWh/yr)"),
                   ("dVg", "Garage voltage drop, UNC (\\%)"), ("VUF", "Maximum VUF, UNC (\\%)"), ("In", "Maximum neutral current, UNC (A)"),
                   ("redIn", "Neutral-current cut, ML (\\%)"), ("redVUF", "VUF cut, ML (\\%)"), ("redVd", "Voltage-drop cut, ML (\\%)"),
                   ("redLV", "LV-loss cut, ML (\\%)"), ("unsML", "Unserved energy, ML (kWh/yr)")]
            m0 = {s: runs[f"main_MIX_{s}"] for s in ("NOEV", "UNC", "ML")}
            b, u, m = m0["NOEV"], m0["UNC"], m0["ML"]
            base = dict(loss=json.load(open(R("results", "v2", "feeder_calibration.json")))["tech_loss_pct"], Vmv=b["Vmv_min_pu"],
                        dVmv=11000 * (b["Vmv_min_pu"] - u["Vmv_min_pu"]), dLoss=1000 * (u["Ploss_MWh"] - b["Ploss_MWh"]),
                        dVg=100 * (b["Vgar_min_pu"] - u["Vgar_min_pu"]), VUF=u["VUF_max_pct"], In=u["In_lv_max_A"],
                        redIn=100 * (1 - m["In_lv_max_A"] / u["In_lv_max_A"]), redVUF=100 * (1 - m["VUF_max_pct"] / u["VUF_max_pct"]),
                        redVd=100 * (1 - (b["Vgar_min_pu"] - m["Vgar_min_pu"]) / (b["Vgar_min_pu"] - u["Vgar_min_pu"])),
                        redLV=100 * (1 - m["Plv_loss_kWh"] / u["Plv_loss_kWh"]), unsML=m["unserved_kWh"])
            with open(R("paper", "tab_ens.tex"), "w", encoding="utf8") as f:
                f.write("% AUTO-GENERATED by code/generalise_analysis.py\n\\begin{tabular}{@{}lrrrr@{}}\n\\toprule\n"
                        "Quantity & Base model & Median & 5--95\\,\\% & Min--max\\\\\n\\midrule\n")
                for k, l in lab:
                    fm = FM[k]
                    f.write(l + " & " + " & ".join(fm.format(x) for x in (base[k], E[k].median())) + " & " + rg(fm, E[k].quantile(.05), E[k].quantile(.95)) + " & " + rg(fm, E[k].min(), E[k].max()) + "\\\\\n")
                f.write("\\bottomrule\n\\end{tabular}\n")
        # -------------------------------------------------------- other feeders
        F = {f: i for f, i in G["feeders"].items() if i["used"]}
        put("WvFdrPub", str(len(G["feeders"]))); put("WvFdrN", str(len(F)))
        if all(runs.get(f"fdr{f}_{s}") for f in F for s in ("NOEV", "UNC", "TA", "ML")):
            rows = []
            for f, i in F.items():
                b, u, t, m = (runs[f"fdr{f}_{s}"] for s in ("NOEV", "UNC", "TA", "ML"))
                rows.append(dict(f=f, name=i["name"].replace(" (Volaii)", ""), nDT=i["nDT"], km=i["route_km"], E=i["E_import"] / 1e6, V=b["Vmv_min_pu"],
                                 dist=i["garage_dist_m"] / 1e3, dV=11000 * (b["Vmv_min_pu"] - u["Vmv_min_pu"]),
                                 dL=1000 * (u["Ploss_MWh"] - b["Ploss_MWh"]), dLp=100 * (u["Ploss_MWh"] / b["Ploss_MWh"] - 1),
                                 S0=100 * b["Sdt_max_pu"], S1=100 * u["Sdt_max_pu"],
                                 rI=100 * (1 - m["In_lv_max_A"] / u["In_lv_max_A"]), rV=100 * (1 - m["VUF_max_pct"] / u["VUF_max_pct"]),
                                 uTA=t["unserved_kWh"], uML=m["unserved_kWh"]))
            D = pd.DataFrame(rows)
            for k, fm in (("dV", "{:.1f}"), ("dL", "{:.0f}"), ("dLp", "{:.2f}"), ("rI", "{:.0f}"), ("rV", "{:.0f}"), ("V", "{:.3f}"), ("km", "{:.1f}"), ("E", "{:.1f}")):
                put(f"WvFdr{k}Min", D[k].min(), fm); put(f"WvFdr{k}Max", D[k].max(), fm)
            i0 = runs["main_MIX_NOEV"]; u0 = runs["main_MIX_UNC"]; m0_ = runs["main_MIX_ML"]; t0 = runs["main_MIX_TA"]
            rsj = json.load(open(R("data", "feeder", "reconstruction_summary.json")))
            cal = json.load(open(R("results", "v2", "feeder_calibration.json")))
            row0 = dict(name="Jalkuri (base)", nDT=rsj["nDT"], km=rsj["route_length_km"], E=cal["E_target_kwh"] / 1e6, V=i0["Vmv_min_pu"],
                        dist=cal["garage_dist_m"] / 1e3, dV=11000 * (i0["Vmv_min_pu"] - u0["Vmv_min_pu"]), dL=1000 * (u0["Ploss_MWh"] - i0["Ploss_MWh"]),
                        S0=100 * i0["Sdt_max_pu"], S1=100 * u0["Sdt_max_pu"], rI=100 * (1 - m0_["In_lv_max_A"] / u0["In_lv_max_A"]),
                        rV=100 * (1 - m0_["VUF_max_pct"] / u0["VUF_max_pct"]), uTA=t0["unserved_kWh"], uML=m0_["unserved_kWh"])
            with open(R("paper", "tab_feeders.tex"), "w", encoding="utf8") as f:
                f.write("% AUTO-GENERATED by code/generalise_analysis.py\n\\begin{tabular}{@{}lrrrrrrrrrr@{}}\n\\toprule\n"
                        "Feeder & DTs & Route & Import & $V_{11,\\min}$ & Distance & $\\Delta V_{11}$ & $\\Delta$Loss & DT peak & $I_N$ cut & VUF cut\\\\\n"
                        " & & km & GWh/yr & pu & km & V & kWh/yr & \\% & \\% & \\%\\\\\n\\midrule\n")
                for r in [row0] + D.to_dict("records"):
                    f.write(f"{r['name']} & {r['nDT']} & {r['km']:.1f} & {r['E']:.2f} & {r['V']:.3f} & {r['dist']:.1f} & {r['dV']:.1f} & {r['dL']:.0f} & "
                            f"{r['S0']:.1f}$\\to${r['S1']:.1f} & {r['rI']:.0f} & {r['rV']:.0f}\\\\\n")
                f.write("\\bottomrule\n\\end{tabular}\n")
