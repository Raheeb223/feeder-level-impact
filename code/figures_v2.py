"""Publication figures for v2 (300 dpi PNG + vector PDF in figures/). Every figure is drawn from
result files in results/v2; no number is typed by hand. The palette is the colour-blind-checked palette of v1
(blue #2a78d6, orange #eb6834, aqua #1baf7a, yellow #eda100) plus neutral greys. Text uses neutral ink
colours. Strategies are grouped: rule-based (grey), optimisation (blue), proposed ML (orange),
perfect-information bound (aqua)."""
import csv, glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures")
R2 = os.path.join(ROOT, "results", "v2")
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
GREY, DARK, MID, LIGHT = "#8c8c8c", "#222222", "#555555", "#d9d9d9"
STRAT_LABEL = {"UNC": "Uncontrolled", "TIMER": "Timer", "TOU": "TOU", "RAND": "Randomised", "VF": "Valley filling",
               "TA": "Transformer-aware", "ML": "ML-assisted", "ORACLE": "Perfect information", "NOEV": "No garage"}
STRAT_COLOR = {"UNC": GREY, "TIMER": GREY, "TOU": GREY, "RAND": GREY, "VF": BLUE, "TA": BLUE, "ML": ORANGE, "ORACLE": AQUA}
W1, W2 = 3.5, 7.2           # single / double column width (in), Elsevier

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
                     "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": MID,
                     "axes.labelcolor": DARK, "xtick.color": MID, "ytick.color": MID, "axes.grid": True,
                     "grid.color": "#ececec", "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 1.5,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300, "pdf.fonttype": 42})


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, name + ".png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("figure", name)


def rcsv(path):
    with open(path, encoding="utf8") as f:
        return list(csv.DictReader(f))


def fig_feeder():
    """GIS-parameterised Jalkuri feeder: reconstructed route, DTs by rating, garage DT, substation."""
    B = {int(r["bus"]): r for r in rcsv(os.path.join(ROOT, "data", "feeder", "buses.csv"))}
    L = rcsv(os.path.join(ROOT, "data", "feeder", "lines.csv")); D = rcsv(os.path.join(ROOT, "data", "feeder", "dts.csv"))
    pcc = json.load(open(os.path.join(R2, "garage_pcc.json")))
    summ = json.load(open(os.path.join(ROOT, "data", "feeder", "reconstruction_summary.json")))
    fig, ax = plt.subplots(figsize=(W1, W1 * 1.1))
    ax.grid(False)
    for l in L:
        a, b = B[int(l["from"])], B[int(l["to"])]
        ax.plot([float(a["x_m"]) / 1e3, float(b["x_m"]) / 1e3], [float(a["y_m"]) / 1e3, float(b["y_m"]) / 1e3], color=MID, lw=0.9, zorder=1)
    kva = np.array([float(d["kVA"]) for d in D])
    xs = np.array([float(B[int(d["bus"])]["x_m"]) / 1e3 for d in D]); ys = np.array([float(B[int(d["bus"])]["y_m"]) / 1e3 for d in D])
    for lo, hi, c, lab in ((0, 199, LIGHT, "100-150 kVA"), (199, 251, BLUE, "200-250 kVA"), (251, 1e9, YELLOW, "500-1000 kVA")):
        m = (kva > lo) & (kva <= hi)
        ax.scatter(xs[m], ys[m], s=8 + kva[m] / 25, color=c, edgecolor=DARK, lw=0.4, zorder=3, label=f"DT {lab} ({m.sum()})")
    g = [d for d in D if d["name"] == pcc["dt_name"]][0]
    gx, gy = float(B[int(g["bus"])]["x_m"]) / 1e3, float(B[int(g["bus"])]["y_m"]) / 1e3
    ax.scatter([gx], [gy], marker="*", s=110, color=ORANGE, edgecolor=DARK, lw=0.5, zorder=6,
               label="Garage DT (200 kVA, on the\nsame pole as a larger DT)")
    ax.scatter([0], [0], marker="s", s=40, color=DARK, zorder=4, label="Matuail 33/11 kV")
    ax.set_xlabel("East (km from substation)"); ax.set_ylabel("North (km)")
    ax.set_aspect("equal")
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    tx = gx + (0.25 if gx < (x0 + x1) / 2 else -0.25) * (x1 - x0)
    ax.annotate("garage DT", xy=(gx, gy), xytext=(tx, gy + 0.12 * (y1 - y0)), fontsize=6.5, color=DARK,
                ha="center", arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.0), zorder=7)
    sx, sy = x0 + 0.05 * (x1 - x0), y1 - 0.06 * (y1 - y0)
    ax.plot([sx, sx + 0.5], [sy, sy], color=DARK, lw=2, solid_capstyle="butt", zorder=7)
    ax.text(sx + 0.25, sy - 0.03 * (y1 - y0), "0.5 km", ha="center", va="top", fontsize=6, color=DARK)
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
    ax.legend(loc="upper center", frameon=False, fontsize=6, bbox_to_anchor=(0.5, -0.17), ncol=2, columnspacing=1.0)
    ax.text(0.99, 0.01, f"{summ['nDT']} DTs, {summ['kVA']/1e3:.1f} MVA\nroute {summ['route_length_km']:.1f} km",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=MID)
    save(fig, "v2_feeder")


def fig_framework():
    """Framework schematic in four columns: input data -> physical models -> coordination -> evaluation."""
    from matplotlib.patches import FancyBboxPatch
    fig, ax = plt.subplots(figsize=(W2, 3.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")
    summ = json.load(open(os.path.join(ROOT, "data", "feeder", "reconstruction_summary.json")))
    cols = (("1  Input data", "#eef3fb", BLUE, (
                ("DPDC GIS layers", f"{summ['nDT']} DTs, {summ['poles_gis']} poles"),
                ("DPDC annual report", "feeder import, losses"),
                ("PGCB, NASA POWER", "demand, temperature"),
                ("Road test of an E3W", "battery current"),
                ("Assumptions", "battery health, drivers"))),
            ("2  Physical models", "#fdf0ea", ORANGE, (
                ("11 kV feeder model", "GIS-based topology,\ncalibrated, OpenDSS"),
                ("Charger models", "Simscape: diode bridge\nand PFC"),
                ("E3W garages", "5-60 vehicles, individual\npacks, 1-min physics"))),
            ("3  Coordination", "#e9f7f1", AQUA, (
                ("Vehicle information", "nameplate, meter history,\nforecasts of need"),
                ("Charging scheduler", "transformer-aware MPC,\n15-min slots"),
                ("Strategies compared", "rules, and planners with\nless or more information"))),
            ("4  Annual evaluation", "#fdf6e3", YELLOW, (
                ("Power flow", "unbalanced, four-wire,\nfeeder and LV line"),
                ("Power quality", "IEEE 519-2022, IEC\n61000-3-2, neutral current"),
                ("Transformer ageing", "IEEE C57.91 and\nIEEE C57.110"))))
    cw, gap, x0 = 22.0, 3.0, 1.0
    for i, (head, bg, ec, boxes) in enumerate(cols):
        x = x0 + i * (cw + gap)
        ax.add_patch(FancyBboxPatch((x, 1), cw, 57, boxstyle="round,pad=0,rounding_size=1.5", fc=bg, ec="none"))
        ax.text(x + cw / 2, 55.8, head, ha="center", va="top", fontsize=7, weight="bold", color=DARK)
        n = len(boxes); top, bot, sep = 51.0, 2.5, 1.6
        h = (top - bot - (n - 1) * sep) / n
        for j, (t, body) in enumerate(boxes):
            y = top - (j + 1) * h - j * sep
            ax.add_patch(FancyBboxPatch((x + 1.2, y), cw - 2.4, h, boxstyle="round,pad=0,rounding_size=1.0",
                                        fc="white", ec=ec, lw=0.9))
            nb = body.count("\n") + 1
            yc = y + h / 2 + 1.5 * nb / 2 - 0.2
            ax.text(x + cw / 2, yc + 0.4, t, ha="center", va="bottom", fontsize=6.0, weight="bold", color=DARK)
            ax.text(x + cw / 2, yc - 0.6, body, ha="center", va="top", fontsize=5.4, color=MID, linespacing=1.15)
        if i < len(cols) - 1:
            ax.annotate("", xy=(x + cw + gap + 0.3, 27.0), xytext=(x + cw - 0.3, 27.0),
                        arrowprops=dict(arrowstyle="-|>,head_width=0.4,head_length=0.7", color=DARK, lw=1.4))
    save(fig, "v2_framework")


def fig_garage():
    """Charging power limit vs SOC of the ten vehicles, and the behaviour distributions."""
    import garage_model as G
    veh = G.make_garage(0)
    beh = G.behaviour(veh, 365, 0)
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.2), gridspec_kw=dict(width_ratios=[1.2, 1, 1]))
    soc = np.linspace(0, 1, 201)
    for v in veh:
        c = BLUE if v.charger == "A" else ORANGE
        axs[0].plot(soc, [1000 * v.pgrid_max(s) for s in soc], color=c, lw=1.0)
    axs[0].plot([], [], color=BLUE, label="LA, charger A"); axs[0].plot([], [], color=ORANGE, label="LI, charger B")
    axs[0].set_xlabel("State of charge"); axs[0].set_ylabel("Grid power limit (W)"); axs[0].legend(frameon=False)
    arr = np.asarray(beh["arr"]).ravel(); dep = np.asarray(beh["dep"]).ravel(); dod = np.asarray(beh["dod"]).ravel()
    bins = np.arange(18, 35, 0.5)
    axs[1].hist(arr, bins, color=BLUE, alpha=0.85, label="plug-in"); axs[1].hist(dep, bins, color=ORANGE, alpha=0.85, label="plug-out")
    axs[1].set_xticks([18, 21, 24, 27, 30, 33]); axs[1].set_xticklabels(["18", "21", "00", "03", "06", "09"])
    axs[1].set_xlabel("Time of day (h)"); axs[1].set_ylabel("Vehicle-nights"); axs[1].legend(frameon=False)
    axs[2].hist(dod, np.linspace(0.45, 1.0, 23), color=AQUA, alpha=0.9)
    axs[2].set_xlabel("Depth of discharge"); axs[2].set_ylabel("Vehicle-nights")
    for a, l in zip(axs, "abc"):
        a.text(-0.2, 1.04, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_garage")


def fig_ml():
    """Task A: actual vs predicted, MAE by model and condition, SHAP, quantile calibration."""
    import pandas as pd
    P = pd.read_csv(os.path.join(R2, "ml", "taskA_test_predictions.csv"))
    M = pd.read_csv(os.path.join(R2, "ml", "taskA_energy_metrics.csv"))
    S = pd.read_csv(os.path.join(R2, "ml", "taskA_shap.csv"))
    Q = pd.read_csv(os.path.join(R2, "ml", "taskA_quantile_calibration.csv"))
    fig, axs = plt.subplots(2, 2, figsize=(W2, 5.0))
    a = axs[0, 0]
    rs = np.random.default_rng(0); i = rs.choice(len(P), 4000, replace=False)
    a.scatter(P.E_true[i], P.E_phys[i], s=3, color=GREY, alpha=0.35, lw=0, label="nameplate physics")
    a.scatter(P.E_true[i], P.E_pi[i], s=3, color=ORANGE, alpha=0.5, lw=0, label="PI-XGBoost")
    lim = [0, float(np.percentile(P[["E_true", "E_phys"]].values, 99.8))]
    a.plot(lim, lim, color=DARK, lw=0.8); a.set_xlim(lim); a.set_ylim(lim)
    a.set_xlabel("True energy to full (kWh)"); a.set_ylabel("Forecast (kWh)"); a.legend(frameon=False, markerscale=3)
    a = axs[0, 1]
    T = M[M.split == "test"].set_index("model")
    order = ["Physics (nameplate)", "Persistence", "Mean-7", "Linear regression", "SVR (RBF)", "Random forest", "MLP", "XGBoost", "PI-XGBoost"]
    lab = ["Physics", "Persist.", "Mean-7", "Linear", "SVR", "RF", "MLP", "XGB", "PI-XGB"]
    x = np.arange(len(order)); w = 0.27
    top = 1.15 * T.loc[order[1:], ["MAE", "MAE_ext", "MAE_lowSOH"]].values.max()
    for j, (col, c, l) in enumerate((("MAE", BLUE, "all"), ("MAE_ext", YELLOW, "5 % deepest DoD"), ("MAE_lowSOH", AQUA, "SOH < 0.7"))):
        a.bar(x + (j - 1) * w, np.minimum(T.loc[order, col], top), w - 0.03, color=c, label=l)
    a.set_xticks(x); a.set_xticklabels(lab, rotation=45, ha="right"); a.set_ylabel("MAE, test garages (kWh)")
    a.set_ylim(0, top)
    for j, col in enumerate(("MAE", "MAE_ext", "MAE_lowSOH")):
        v = T.loc["Physics (nameplate)", col]
        if v > top:
            a.text((j - 1) * w, top * 0.98, f"{v:.1f}", ha="center", va="top", fontsize=5.5, color="white", rotation=90)
    a.legend(frameon=False, loc="upper right")
    a = axs[1, 0]
    s = S[S.model == "PI-XGBoost (kappa)"].sort_values("mean_abs_shap").tail(8)
    names = {"ratio_mean7": "7-night energy ratio", "E_phys": "physics energy", "E_mean7": "7-night mean energy",
             "soc_hat": "SOC estimate", "E_lag1": "last night's energy", "is_li": "Li-ion", "V": "pack voltage",
             "E_lag2": "energy 2 nights ago", "Tamb": "ambient temp.", "Pdc": "rated power", "Ah_nom": "nameplate Ah",
             "arr": "plug-in time", "dow": "day of week", "is_B": "charger B", "dep_lag1": "last plug-out",
             "dep_mean7": "7-night plug-out", "dep_sd7": "plug-out s.d.", "arr_mean7": "7-night plug-in"}
    a.barh([names.get(f, f) for f in s.feature], s.mean_abs_shap, color=ORANGE)
    a.set_xlabel("Mean |SHAP| of the correction $\\kappa$"); a.grid(axis="y", visible=False)
    a = axs[1, 1]
    for tgt, c, l in (("E", ORANGE, "energy"), ("D", BLUE, "plug-out")):
        q = Q[(Q.split == "test") & (Q.target == tgt)].sort_values("alpha")
        a.plot(q.alpha, q.coverage, "o-", color=c, ms=4, label=l)
    a.plot([0, 1], [0, 1], color=DARK, lw=0.8); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.set_xlabel("Nominal quantile"); a.set_ylabel("Empirical coverage (test)"); a.legend(frameon=False)
    for a, l in zip(axs.ravel(), "abcd"):
        a.text(-0.16, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_ml")


def fig_spectra():
    """Simscape harmonic spectra of the garage (phase a and neutral) for mixed, all-A and all-B."""
    import pandas as pd
    S = pd.read_csv(os.path.join(R2, "pq_v2_cluster_spectra.csv"))
    S = S[(S.h <= 25) & (S.h % 2 == 1)].reset_index(drop=True)
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.3))
    w = 0.27
    h = S.h.values[1:]
    for j, (case, c, l) in enumerate((("A_N10", BLUE, "all A"), ("MIX_N10", YELLOW, "mixed"), ("B_N10", ORANGE, "all B"))):
        rel = np.mean([S[f"{case}_ph{p}"].values[1:] / S[f"{case}_ph{p}"].iloc[0] for p in (1, 2, 3)], axis=0)
        axs[0].bar(np.arange(len(h)) + (j - 1) * w, 100 * rel, w - 0.02, color=c, label=l)
        axs[1].bar(np.arange(len(h)) + (j - 1) * w, S[case + "_In"].values[1:] / np.sqrt(2), w - 0.02, color=c, label=l)
    for a in axs:
        a.set_xticks(np.arange(len(h))); a.set_xticklabels(h.astype(int)); a.set_xlabel("Harmonic order")
    axs[0].set_ylabel("Phase current (% of $I_1$)"); axs[1].set_ylabel("Neutral current (A rms)")
    axs[0].legend(frameon=False)
    for a, l in zip(axs, "ab"):
        a.text(-0.18, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_spectra")


def _run(name):
    p = os.path.join(R2, "runs", name + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def _days(name):
    import pandas as pd
    p = os.path.join(R2, "runs", name + "_days.csv")
    return pd.read_csv(p) if os.path.exists(p) else None


STRATS9 = ["UNC", "TIMER", "TOU", "RAND", "VF", "TA", "HIST", "ML", "ORACLE"]
STRAT_LABEL["HIST"] = "Statistical (HIST)"
STRAT_COLOR["HIST"] = YELLOW
SHORT = {"UNC": "UNC", "TIMER": "Timer", "TOU": "TOU", "RAND": "Rand", "VF": "VF", "TA": "TA", "HIST": "HIST",
         "ML": "ML", "ORACLE": "Perfect"}


def fig_profiles():
    """Mean nightly garage power by strategy (mixed garage) and the night of the highest DT loading."""
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.4))
    t = 12 + 0.25 * np.arange(96) + 0.125
    for s, ls in (("UNC", "-"), ("TOU", "--"), ("TA", "-"), ("ML", "-"), ("ORACLE", ":")):
        p = os.path.join(R2, "runs", f"main_MIX_{s}_prof.npz")
        if not os.path.exists(p):
            continue
        Pg = np.load(p)["Pg"]
        axs[0].plot(t, Pg.mean(axis=0), ls, color=STRAT_COLOR[s], lw=1.3, label=SHORT[s])
    axs[0].set_xlim(18, 34); axs[0].set_xticks([18, 21, 24, 27, 30, 33]); axs[0].set_xticklabels(["18", "21", "00", "03", "06", "09"])
    axs[0].set_xlabel("Time of day (h)"); axs[0].set_ylabel("Mean garage power (kW)")
    axs[0].legend(frameon=False, ncol=5, fontsize=6, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=1.6, columnspacing=0.8)
    d = _days("main_MIX_UNC")
    if d is not None:
        k = int(d.Sdt_max.idxmax())
        base = np.load(os.path.join(R2, "runs", "main_MIX_UNC_prof.npz"))["base"][k]
        # per-unit feeder load x mean feeder load x share of the garage DT (by kVA) = other customers of the DT (kW)
        D = rcsv(os.path.join(ROOT, "data", "feeder", "dts.csv")); cal = json.load(open(os.path.join(R2, "feeder_calibration.json")))
        kg = [float(x["kVA"]) for x in D if x["name"] == cal["garage_dt"]][0]
        base = base * cal["P_mean_load_kw"] * kg / sum(float(x["kVA"]) for x in D)
        axs[1].fill_between(t, 0, base, color=LIGHT, label="other customers")
        for s in ("UNC", "ML"):
            p = os.path.join(R2, "runs", f"main_MIX_{s}_prof.npz")
            if os.path.exists(p):
                axs[1].plot(t, base + np.load(p)["Pg"][k], color=STRAT_COLOR[s], lw=1.3, label=f"with garage, {SHORT[s]}")
        axs[1].set_xlim(12, 36); axs[1].set_xticks([12, 18, 24, 30, 36]); axs[1].set_xticklabels(["12", "18", "00", "06", "12"])
        axs[1].set_xlabel("Time of day (h), night %d of 2023" % (k + 1)); axs[1].set_ylabel("Garage-DT load (kW)")
        axs[1].legend(frameon=False, fontsize=6)
    for a, l in zip(axs, "ab"):
        a.text(-0.14, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_profiles")


def fig_strategies():
    """Strategy comparison for the mixed garage: effect of the garage over the no-garage case."""
    base = _run("main_MIX_NOEV")
    rows = [(s, _run(f"main_MIX_{s}")) for s in STRATS9]
    rows = [(s, r) for s, r in rows if r]
    panels = (("unserved_kWh", "Unserved energy (kWh/yr)", 1.0, False),
              ("Sdt_max_pu", "Increase of DT peak (% of rating)", 100.0, True),
              ("In_lv_max_A", "Max. neutral current, LV line (A)", 1.0, False),
              ("VUF_max_pct", "Max. VUF at garage (%)", 1.0, False),
              ("Vgar_min_pu", "Garage voltage drop (% of 230 V)", 100.0, "vdrop"),
              ("Plv_loss_kWh", "LV-line loss (kWh/yr)", 1.0, False))
    fig, axs = plt.subplots(2, 3, figsize=(W2, 4.2))
    x = np.arange(len(rows))
    for a, (k, lab, sc, delta) in zip(axs.ravel(), panels):
        if delta == "vdrop":
            v = [sc * (base["Vgar_min_pu"] - r["Vgar_min_pu"]) for _, r in rows]
        elif delta:
            v = [sc * (r[k] - base[k]) for _, r in rows]
        else:
            v = [sc * r[k] for _, r in rows]
        a.bar(x, v, 0.7, color=[STRAT_COLOR[s] for s, _ in rows])
        a.set_xticks(x); a.set_xticklabels([SHORT[s] for s, _ in rows], rotation=60, ha="right", fontsize=6)
        a.set_title(lab, fontsize=7, color=DARK, loc="left", x=0.02); a.grid(axis="x", visible=False)
    for a, l in zip(axs.ravel(), "abcdef"):
        a.text(-0.16, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=GREY, label="rule-based"), Patch(color=BLUE, label="optimisation, no forecast"),
                        Patch(color=YELLOW, label="optimisation, statistical forecast"),
                        Patch(color=ORANGE, label="optimisation, ML forecast (proposed)"), Patch(color=AQUA, label="perfect information")],
               loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.06), fontsize=6.5)
    fig.tight_layout()
    save(fig, "v2_strategies")


def fig_pq():
    """IEEE 519 at the PCC: weekly 95th-percentile TDD and 3rd harmonic vs limits; THDv at the DT."""
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.3))
    cases = (("MIX", "mixed"), ("A", "all A"), ("B", "all B"))
    strats = ("UNC", "TOU", "TA", "ML")
    w = 0.2
    for j, s in enumerate(strats):
        for i, (key, ylab, lim_key) in enumerate((("TDD_week_p95_max", "Weekly P95 TDD (%)", "TDD_lim"),
                                                   ("I3_week_p95_max", "Weekly P95 $I_3/I_L$ (%)", "I3_lim"))):
            vals = [(_run(f"main_{c}_{s}") or {}).get(key, np.nan) for c, _ in cases]
            axs[i].bar(np.arange(3) + (j - 1.5) * w, vals, w - 0.02, color=STRAT_COLOR[s], label=SHORT[s],
                       hatch="////" if s == "TOU" else None, edgecolor="white", lw=0)
        vals = [(_run(f"main_{c}_{s}") or {}).get("THDv_dt_max_pct", np.nan) for c, _ in cases]
        axs[2].bar(np.arange(3) + (j - 1.5) * w, vals, w - 0.02, color=STRAT_COLOR[s], label=SHORT[s],
                   hatch="////" if s == "TOU" else None, edgecolor="white", lw=0)
    r = _run("main_MIX_UNC") or {}
    for i, (lk, lab) in enumerate((("TDD_lim", "limit"), ("I3_lim", "limit"))):
        if lk in r:
            axs[i].axhline(r[lk], color=DARK, lw=0.9, ls="--"); axs[i].text(2.45, r[lk], lab, va="bottom", ha="right", fontsize=6, color=DARK)
    axs[2].axhline(8.0, color=DARK, lw=0.9, ls="--"); axs[2].text(2.45, 8.0, "limit 8 %", va="bottom", ha="right", fontsize=6, color=DARK)
    axs[2].set_ylim(0, 9)
    labs = ("Weekly P95 TDD (%)", "Weekly P95 $I_3/I_L$ (%)", "Max. THD$_v$ at DT LV bus (%)")
    for a, l, yl in zip(axs, "abc", labs):
        a.set_xticks(np.arange(3)); a.set_xticklabels([c[1] for c in cases]); a.set_ylabel(yl); a.grid(axis="x", visible=False)
        a.text(-0.2, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    axs[0].legend(frameon=False, fontsize=6, loc="upper right")
    fig.tight_layout()
    save(fig, "v2_pq")


def fig_thermal():
    """Garage-DT hot spot and ageing: daily hot spot vs ambient (main case) and ageing under DT preload."""
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.4))
    d0, d1 = _days("main_MIX_NOEV"), _days("main_MIX_UNC")
    if d0 is not None and d1 is not None:
        axs[0].scatter(d0.Tamb_max, d0.thH_max, s=14, color=LIGHT, lw=0, label="no garage")
        axs[0].scatter(d1.Tamb_max, d1.thH_max, s=4, color=GREY, lw=0, label="garage, UNC")
        axs[0].set_xlabel("Daily max. ambient (°C)"); axs[0].set_ylabel("Daily max. hot spot (°C)")
        axs[0].legend(frameon=False, markerscale=3)
    groups = (("main_MIX", "21 %"), ("stress80", "80 %"), ("stress100", "100 %"))
    strats = ("UNC", "TOU", "VF", "TA", "HIST", "ML", "ORACLE")
    w = 0.12
    for j, s in enumerate(strats):
        v = []
        for g, _ in groups:
            r, b = _run(f"{g}_{s}"), _run(f"{g}_NOEV")
            v.append(r["ageing_h_per_yr"] - b["ageing_h_per_yr"] if r and b else np.nan)
        axs[1].bar(np.arange(3) + (j - 3) * w, v, w - 0.01, color=STRAT_COLOR[s], label=SHORT[s],
                   hatch="////" if s in ("TOU", "VF") else None, edgecolor="white", lw=0.3)
        if s == "UNC":       # value of uncontrolled charging above each group (symlog axis is linear below 0.1)
            for i, x in enumerate(v):
                if np.isfinite(x):
                    axs[1].text(i, x * (1.6 if x > 0.1 else 1.0) + (0.0 if x > 0.1 else 0.06), f"UNC {x:.2g}",
                                ha="center", va="bottom", fontsize=6, color=DARK)
    axs[1].set_xticks(np.arange(3)); axs[1].set_xticklabels([f"DT peak {l}" for _, l in groups])
    axs[1].set_ylabel("Ageing added by garage (h/yr)"); axs[1].set_yscale("symlog", linthresh=0.1)
    axs[1].set_ylim(0, 40); axs[1].legend(frameon=False, fontsize=6, ncol=2, loc="upper left", handlelength=1.0, columnspacing=0.8, bbox_to_anchor=(0.0, 0.97))
    axs[1].grid(axis="x", visible=False)
    for a, l in zip(axs, "ab"):
        a.text(-0.16, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_thermal")


def _after(name, col="In_lv_max"):
    """Maximum over the nights after the first seven (no charging history yet)."""
    return max(float(r[col]) for r in rcsv(os.path.join(R2, "runs", name + "_days.csv")) if int(r["day"]) >= 7)


def fig_pareto():
    """Trade-off between grid stress and unserved energy over the forecast quantiles."""
    import glob as _g
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.6))
    for prefix, c, lab in (("pareto_ML", ORANGE, "ML ($q_E$, $q_D$ sweep)"), ("pareto_HIST", YELLOW, "HIST (quantile sweep)"),
                           ("pareto_TA", BLUE, "TA (assumed plug-out sweep)")):
        R = [json.load(open(p)) for p in sorted(_g.glob(os.path.join(R2, "runs", prefix + "*.json")))]
        if not R:
            continue
        u = np.array([r["unserved_kWh"] for r in R])
        for a, k in zip(axs, ("In", "Sdt_max_pu")):
            y = np.array([_after(r["name"]) for r in R]) if k == "In" else 100 * np.array([r[k] for r in R])
            a.scatter(u, y, s=14, color=c, edgecolor="white", lw=0.4, label=lab, zorder=3)
            o = np.argsort(u); front = []; best = np.inf
            for i in o:
                if y[i] < best:
                    front.append(i); best = y[i]
            a.plot(u[front], y[front], color=c, lw=0.9, zorder=2)
    for s, mk in (("UNC", "s"), ("TOU", "^"), ("ORACLE", "D")):
        r = _run(f"main_MIX_{s}")
        if r:
            for a, k in zip(axs, ("In", "Sdt_max_pu")):
                a.scatter(r["unserved_kWh"], _after(f"main_MIX_{s}") if k == "In" else 100 * r[k], marker=mk, s=26, color=STRAT_COLOR[s],
                          edgecolor=DARK, lw=0.5, label=SHORT[s], zorder=4)
    axs[0].set_ylabel("Max. neutral current after\nstart-up week (A)"); axs[1].set_ylabel("DT peak loading (% of rating)")
    for a, l in zip(axs, "ab"):
        a.set_xlabel("Unserved energy (kWh/yr)"); a.set_xscale("log")
        a.text(-0.16, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    axs[0].set_ylim(18.2, 27)
    axs[0].legend(frameon=False, fontsize=6, loc="upper right", ncol=2)
    fig.tight_layout()
    save(fig, "v2_pareto")


def fig_sens():
    """Garage size 5-20 vehicles and one-at-a-time sensitivity of the ML benefit."""
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.4))
    Ns = (5, 10, 15, 20)
    name = lambda n, s: f"main_MIX_{s}" if n == 10 else f"N{n}_{s}"
    for s in ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE"):
        for a, f in zip(axs[:2], (lambda r, b: 100 * (r["Sdt_max_pu"] - b["Sdt_max_pu"]), lambda r, b: r["unserved_pct"])):
            y = []
            for n in Ns:
                r, b = _run(name(n, s)), _run(name(n, "NOEV"))
                y.append(f(r, b) if r and b else np.nan)
            a.plot(Ns, y, "o--" if s == "TOU" else "o-", color=STRAT_COLOR[s], ms=3.5, lw=1.1, label=SHORT[s])
    axs[0].set_ylabel("DT peak increase (%)"); axs[1].set_ylabel("Unserved energy (% of need)")
    for a in axs[:2]:
        a.set_xlabel("Vehicles in garage"); a.set_xticks(Ns)
    axs[0].legend(frameon=False, fontsize=6, ncol=2)
    cases = (("main_MIX", "base case"), ("locnear", "nearest DT"), ("locmid", "median DT"), ("lv50", "LV 50 m"), ("lv300", "LV 300 m"),
             ("phaseone", "one phase"), ("phasebal", "balanced phases"), ("highload", "high feeder load"),
             ("stress80", "DT preload 80 %"), ("stress100", "DT preload 100 %"), ("N5", "5 vehicles"), ("N15", "15 vehicles"), ("N20", "20 vehicles"))
    v, w, labs = [], [], []
    for c, l in cases:
        r, u = _run(f"{c}_ML"), _run(f"{c}_UNC")
        if r and u:
            v.append(100 * (1 - r["In_lv_max_A"] / u["In_lv_max_A"])); w.append(100 * (1 - _after(f"{c}_ML") / _after(f"{c}_UNC"))); labs.append(l)
    axs[2].barh(np.arange(len(v)) + 0.2, v, 0.38, color=GREY, label="all nights")
    axs[2].barh(np.arange(len(v)) - 0.2, w, 0.38, color=ORANGE, label="after start-up week")
    axs[2].legend(frameon=False, fontsize=5.5, loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=2, columnspacing=0.6, handlelength=1.0)
    axs[2].set_yticks(np.arange(len(v))); axs[2].set_yticklabels(labs, fontsize=6)
    axs[2].set_xlabel("Neutral-current cut (%)"); axs[2].grid(axis="y", visible=False)
    for a, l in zip(axs, "abc"):
        a.text(-0.24 if l != "c" else -0.45, 1.06, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_sens")


def fig_convergence():
    """Running annual estimates over the nights and the spread over the replicate garages."""
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.4))
    for s in ("UNC", "TA", "ML"):
        d = _days(f"main_MIX_{s}")
        if d is None:
            continue
        n = np.arange(1, len(d) + 1)
        axs[0].plot(n, 365 * np.cumsum(d.unserved) / n, color=STRAT_COLOR[s], lw=1.1, label=SHORT[s])
    axs[0].set_xlabel("Nights simulated"); axs[0].set_ylabel("Running annual unserved (kWh/yr)")
    axs[0].legend(frameon=False)
    strats = ("UNC", "TOU", "TA", "HIST", "ML", "ORACLE")
    for j, s in enumerate(strats):
        v = []
        for g in range(201, 226):
            r, u = _run(f"rep_g{g}_{s}"), _run(f"rep_g{g}_UNC")
            if r and u:
                v.append(100 * (1 - r["In_lv_max_A"] / u["In_lv_max_A"]) if s != "UNC" else 0.0)
        if v:
            axs[1].scatter(np.full(len(v), j) + np.linspace(-0.15, 0.15, len(v)), v, s=5, alpha=0.7, lw=0, color=STRAT_COLOR[s])
            axs[1].plot([j - 0.25, j + 0.25], [np.mean(v)] * 2, color=DARK, lw=1.2)
    axs[1].set_xticks(range(len(strats))); axs[1].set_xticklabels([SHORT[s] for s in strats], rotation=45, ha="right")
    axs[1].set_ylabel("Neutral-current cut vs UNC (%)"); axs[1].grid(axis="x", visible=False)
    for j, s in enumerate(strats):
        v = [_run(f"rep_g{g}_{s}")["unserved_kWh"] for g in range(201, 226) if _run(f"rep_g{g}_{s}")]
        if v:
            axs[2].scatter(np.full(len(v), j) + np.linspace(-0.15, 0.15, len(v)), v, s=5, alpha=0.7, lw=0, color=STRAT_COLOR[s])
            axs[2].plot([j - 0.25, j + 0.25], [np.mean(v)] * 2, color=DARK, lw=1.2)
    axs[2].set_xticks(range(len(strats))); axs[2].set_xticklabels([SHORT[s] for s in strats], rotation=45, ha="right")
    axs[2].set_ylabel("Unserved energy (kWh/yr)"); axs[2].grid(axis="x", visible=False)
    for a, l in zip(axs, "abc"):
        a.text(-0.16, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_convergence")


def fig_general():
    """Generalisation: (a) unserved energy under behaviour shift, (b) reconstruction ensemble: 11 kV effects, (c) ML cuts."""
    import pandas as pd
    from shift_cases import SHIFTS
    lab = {"early": "early\nplug-out", "irregular": "irreg-\nular", "aged": "aged\nLA", "roadtest": "small\npack", "socnoise": "SOC\nnoise",
           "light": "shallow\nuse", "regime": "new\nhours", "restday": "rest\nday"}
    E = pd.read_csv(os.path.join(R2, "ensemble_summary.csv"))
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.6), gridspec_kw=dict(width_ratios=[2.1, 1, 1]))
    sc = [s for s in lab if s in SHIFTS]
    for j, (s, c) in enumerate((("UNC", GREY), ("TA", BLUE), ("HIST", YELLOW), ("ML", ORANGE), ("MLDR", AQUA))):
        y = []
        for k in sc:
            r = [_run(f"shift_{k}_g{g}_{s}") for g in range(401, 405)]
            y.append(100 * sum(x["unserved_kWh"] for x in r) / sum(1e3 * x["E_need_MWh"] for x in r))
        axs[0].plot(np.arange(len(sc)) + (j - 2) * 0.15, y, "osD^v"[j], ms=4, color=c, mec="none", label=SHORT.get(s, "ML-DR"))
    axs[0].set_xticks(range(len(sc))); axs[0].set_xticklabels([lab[k] for k in sc], fontsize=5.5)
    axs[0].set_yscale("log"); axs[0].set_ylabel("Unserved energy (% of need)")
    axs[0].legend(frameon=False, ncol=5, loc="lower center", bbox_to_anchor=(0.5, 1.0), columnspacing=0.8, handlelength=1.0, fontsize=6.5); axs[0].set_yticks([0.3, 1, 3, 10]); axs[0].set_yticklabels(["0.3", "1", "3", "10"]); axs[0].minorticks_off(); axs[0].grid(axis="x", visible=False)
    axs[1].scatter(E.dist * 1e-3, E.dVmv, s=10, color=BLUE, lw=0)
    axs[1].set_xlabel("Route to garage DT (km)"); axs[1].set_ylabel("11 kV voltage change, UNC (V)")
    axs[1].set_ylim(0, None)
    bx = axs[2].boxplot([E.redIn, E.redVUF, E.redVd, E.redLV], whis=(0, 100), widths=0.5, patch_artist=True,
                        medianprops=dict(color=DARK), whiskerprops=dict(color=MID), capprops=dict(color=MID))
    for b in bx["boxes"]:
        b.set(facecolor=ORANGE, edgecolor=MID, lw=0.6)
    axs[2].set_xticklabels(["$I_N$", "VUF", "$\\Delta V$", "LV loss"]); axs[2].set_ylabel("Cut by ML vs UNC (%)")
    axs[2].grid(axis="x", visible=False); axs[2].axhline(0, color=MID, lw=0.6)
    for a, l in zip(axs, "abc"):
        a.text(-0.16, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout()
    save(fig, "v2_general")


def fig_multi():
    """Many garages on the feeder: lowest 11 kV voltage, added loss, feeder peak, maximum DT loading."""
    import pandas as pd
    D = pd.read_csv(os.path.join(R2, "multi_garage.csv")); b = D[D.strategy == "NOEV"].iloc[0]
    fig, axs = plt.subplots(1, 4, figsize=(W2, 2.2))
    q = {"V": lambda d: d.Vmv_min, "L": lambda d: 100 * (d.loss_MWh / b.loss_MWh - 1), "P": lambda d: d.Phead_max_kW / 1e3, "S": lambda d: 100 * d.Sdt_max}
    lab = ["Lowest 11 kV voltage (pu)", "Added feeder loss (%)", "Feeder peak (MW)", "Max. DT loading (%)"]
    for ax, k, l in zip(axs, q, lab):
        for s, c, mk in (("UNC", GREY, "o"), ("TOU", BLUE, "s"), ("ML", ORANGE, "^")):
            g = D[D.strategy == s].copy(); g["y"] = q[k](g); h = g.groupby("K").y
            x = np.array(sorted(g.K.unique())); m, lo, hi = h.mean().to_numpy(), h.min().to_numpy(), h.max().to_numpy()
            ax.fill_between(x, lo, hi, color=c, alpha=0.15, lw=0)
            ax.plot(x, m, color=c, marker=mk, ms=3, label={"UNC": "Uncontrolled", "TOU": "TOU", "ML": "ML planner"}[s])
        ax.set_xlabel("Garages"); ax.set_ylabel(l); ax.set_xlim(0, 60)
    axs[0].axhline(b.Vmv_min, color=DARK, lw=0.8, ls=":"); axs[2].axhline(b.Phead_max_kW / 1e3, color=DARK, lw=0.8, ls=":")
    axs[3].axhline(100, color=DARK, lw=0.8, ls="--")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.07))
    for a, l in zip(axs, "abcd"):
        a.text(-0.3, 1.03, f"({l})", transform=a.transAxes, fontsize=8, color=DARK)
    fig.tight_layout(w_pad=0.6)
    save(fig, "v2_multi")


if __name__ == "__main__":
    which = sys.argv[1:] or ["feeder"]
    for w in which:
        globals()["fig_" + w]()
