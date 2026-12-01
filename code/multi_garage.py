"""Many garages on the Jalkuri feeder: K ten-vehicle garages at K different DTs, one year, 15-min steps.

Protocol (fixed before the run): K = 1, 5, 10, 20, 30, 40, 59 (one at every DT); ten random placements per K (one for K = 59
per strategy and draw of profiles); the garage at each DT is drawn from the 26 simulated garages (case study and replicates
201-225), so the garages differ in vehicles, batteries and drivers. Strategies: UNC, TOU and ML; each garage follows its own
schedule (no coordination between garages). The profiles were computed at the case-study DT; the LV connection is not
modelled here, the garage is a balanced three-phase load at the DT secondary (4/3/3 vehicles per phase) with the displacement
power factor of the mixed garage (Simscape). DT loading: apparent power at the LV side. The load of the other customers,
calibration and 11 kV model are those of feeder_dss.
Output: results/v2/multi_garage.csv
Usage: python multi_garage.py"""
import json, os, sys, time
import numpy as np
import pandas as pd
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "results", "v2", "runs")
KS = (1, 5, 10, 20, 30, 40, 59)
DRAWS = 10
STRAT = ("UNC", "TOU", "ML")
POOL = ["main_MIX"] + [f"rep_g{g}" for g in range(201, 226)]


def year(job):
    """One year of hourly-resolved base load and 15-min garage load; returns the annual indices."""
    import opendssdirect as dss
    from feeder_dss import Feeder
    from evaluate_v2 import load_inputs, window
    K, draw, s = job
    t0 = time.time()
    F = Feeder(n_ev=1)
    cal = json.load(open(os.path.join(ROOT, "results", "v2", "feeder_calibration.json")))
    Dn, _ = load_inputs(); nd = Dn.shape[0]
    base = np.stack([window(Dn, d) for d in range(nd)])                    # (nd, 96)
    n = len(F.dts); kva = np.array([float(d["kVA"]) for d in F.dts]); share = np.array(F.share)
    rs = np.random.default_rng([17, K, draw])
    sel = rs.choice(n, K, replace=False) if K else np.array([], int)
    pick = rs.integers(0, len(POOL), K)
    Pg = np.zeros((K, nd, 96))
    if s != "NOEV":
        for j in range(K):
            Pg[j] = np.load(os.path.join(RUNS, f"{POOL[pick[j]]}_{s}_prof.npz"))["Pg"]
    cl = pd.read_csv(os.path.join(ROOT, "results", "v2", "pq_v2_clusters.csv")).set_index("Case")
    pf = float(cl.loc["MIX_N10", "DPF"])
    # garage loads at the DT secondaries (three-phase, balanced)
    Vll = F.p["V_LL_lv"]
    for j, i in enumerate(sel):
        bus = "glv.1.2.3" if i == F.ig else f"t{i}.1.2.3"
        dss.Text.Command(f"new load.mg{j} bus1={bus} phases=3 kv={Vll} kw=0 pf={pf:.4f} model=1 vminpu=0.7 vmaxpu=1.3")
    dss.Text.Command("calcvoltagebases")
    ld = []
    for i in range(n):
        if i == F.ig:
            ld += [(f"oc{p+1}", share[i] * F.unb[p]) for p in range(3)]
        else:
            ld.append((f"ld{i}", share[i]))
    idx = []
    for nm, w in ld:
        dss.Loads.Name(nm); idx.append((dss.Loads.Idx(), w))
    gidx = []
    for j in range(K):
        dss.Loads.Name(f"mg{j}"); gidx.append(dss.Loads.Idx())
    names = dss.Circuit.AllNodeNames()
    mvm = np.array([x.split(".")[0] in set(F.mv_bus_names) for x in names])
    P_mean = cal["P_mean_load_kw"]; loss = 0.0; E_g = 0.0; vmin = 9.0; Iheadmax = 0.0; Pmax = 0.0
    n95 = 0
    first = None
    l0 = [l for l in F.lines if int(l["from"]) == 0]
    heads = [f"line.l{l['to']}" for l in l0]
    for d in range(nd):
        for t in range(96):
            b = P_mean * base[d, t]
            for i, w in idx:
                dss.Loads.Idx(i); dss.Loads.kW(b * w)
            for j in range(K):
                dss.Loads.Idx(gidx[j]); dss.Loads.kW(float(Pg[j, d, t]))
            dss.Solution.Solve()
            if not dss.Solution.Converged():
                raise RuntimeError("no convergence")
            v = np.array(dss.Circuit.AllBusMagPu())[mvm].min()
            vmin = min(vmin, v); n95 += v < 0.95
            loss += dss.Circuit.Losses()[0] / 1e3 * 0.25
            Pmax = max(Pmax, -dss.Circuit.TotalPower()[0])
            for h in heads:
                dss.Circuit.SetActiveElement(h); Iheadmax = max(Iheadmax, dss.CktElement.CurrentsMagAng()[0], dss.CktElement.CurrentsMagAng()[2],
                                                               dss.CktElement.CurrentsMagAng()[4])
    # DT loading (LV side)
    tg_o = np.tan(np.arccos(F.p["pf_load"])); tg_g = np.tan(np.arccos(pf))
    S1 = np.zeros(n)
    for i in range(n):
        P = P_mean * share[i] * base; Q = P * tg_o
        for j in np.where(sel == i)[0]:
            P = P + Pg[j]; Q = Q + Pg[j] * tg_g
        S1[i] = np.sqrt(P ** 2 + Q ** 2).max() / kva[i]
    Pgt = Pg.sum(axis=0)
    out = dict(K=K, draw=draw, strategy=s, Vmv_min=vmin, h_below95=n95 * 0.25, loss_MWh=loss / 1e3, Phead_max_kW=Pmax, Ihead_max_A=Iheadmax,
               Pg_peak_kW=float(Pgt.max()), Pg_energy_MWh=float(Pgt.sum() * 0.25 / 1e3), coincidence=float(Pgt.max() / max(sum(Pg[j].max() for j in range(K)), 1e-9)),
               n_dt_over100=int((S1 > 1).sum()), n_dt_over80=int((S1 > 0.8).sum()), Sdt_max=float(S1.max()), runtime_s=time.time() - t0)
    return out


def jobs():
    J = [(0, 0, "NOEV")]
    for K in KS:
        for dr in range(DRAWS if K < 59 else DRAWS):
            for s in STRAT:
                J.append((K, dr, s))
    return J


if __name__ == "__main__":
    J = jobs()
    print(len(J), "years", flush=True)
    R = []
    p_out = os.path.join(ROOT, "results", "v2", "multi_garage.csv")
    with Pool(int(os.environ.get("NPROC", 10))) as P:
        for r in P.imap_unordered(year, J):
            R.append(r); pd.DataFrame(R).to_csv(p_out, index=False)
            print(r, flush=True)
    R = pd.DataFrame(R).sort_values(["K", "draw", "strategy"]); R.to_csv(p_out, index=False)
