"""Many garages with explicit LV connections (revision 3).

Same protocol as multi_garage.py (K = 1, 5, 10, 20, 30, 40, 59 garages at distinct DTs, ten random placements per K, garages
drawn from the 26 simulated garages), but every garage is connected like the case-study garage: the DT secondary gets an explicit
neutral earthed through Rg_dt, a four-wire AAC Wasp line of lv_len_m feeds the garage, whose neutral is earthed through Rg_garage,
and the garage draws its per-phase power (from the r3pool runs) between each phase and the neutral. The other customers of each
garage DT are spread over the phases as at the case-study DT. Each placement is solved twice, with explicit LV lines ('lv') and
with the garage as a balanced three-phase load at the DT secondary ('bal', as in multi_garage.py), so the two can be compared on
identical profiles. Strategies: UNC, TOU (23:00 start), ML and ML-F (ML with the feeder signal, fsig_K = 59).
Output: results/v2/multi_garage_lv.csv
Usage: python multi_garage_lv.py"""
import json, os, time
import numpy as np
import pandas as pd
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = os.path.join(ROOT, "results", "v2", "runs_r3")
KS = (1, 5, 10, 20, 30, 40, 59)
DRAWS = 10
STRAT = ("UNC", "TOU", "ML", "MLF")
POOL = [0] + list(range(201, 226))


def year(job):
    import opendssdirect as dss
    from feeder_dss import Feeder
    from evaluate_v2 import load_inputs, window
    K, draw, s, mode = job
    t0 = time.time()
    F = Feeder(n_ev=1)
    p = F.p
    cal = json.load(open(os.path.join(ROOT, "results", "v2", "feeder_calibration.json")))
    Dn, _ = load_inputs(); nd = Dn.shape[0]
    base = np.stack([window(Dn, d) for d in range(nd)])
    n = len(F.dts); kva = np.array([float(d["kVA"]) for d in F.dts]); share = np.array(F.share)
    rs = np.random.default_rng([17, K, draw])                       # same placements as multi_garage.py
    sel = rs.choice(n, K, replace=False) if K else np.array([], int)
    pick = rs.integers(0, len(POOL), K)
    Pph = np.zeros((K, nd, 3, 96))
    if s != "NOEV":
        for j in range(K):
            Pph[j] = np.load(os.path.join(RUNS, f"r3pool_g{POOL[pick[j]]}_{s}_prof.npz"))["Pph"]
    if os.environ.get("MGTEST"):                                     # smoke test on the first nights only
        nd = int(os.environ["MGTEST"]); base = base[:nd]; Pph = Pph[:, :nd]
    Pg = Pph.sum(axis=2)
    cl = pd.read_csv(os.path.join(ROOT, "results", "v2", "pq_v2_clusters.csv")).set_index("Case")
    pf = float(cl.loc["MIX_N10", "DPF"])
    Vlv = p["V_LL_lv"]; Vph = Vlv / np.sqrt(3); unb = F.unb
    gar = []                                                         # (bus of the garage, line name or None)
    for j, i in enumerate(sel):
        if mode == "bal":
            bus = "glv.1.2.3" if i == F.ig else f"t{i}.1.2.3"
            dss.Text.Command(f"new load.mg{j} bus1={bus} phases=3 kv={Vlv} kw=0 pf={pf:.4f} model=1 vminpu=0.7 vmaxpu=1.3")
            gar.append((None, None))
            continue
        if i == F.ig:
            gb, ln = "gar", "line.lvg"
        else:
            d = F.dts[i]
            dss.Text.Command(f"edit transformer.t{i} buses=[b{d['bus']} t{i}.1.2.3.4]")
            dss.Text.Command(f"new reactor.rgdt{i} phases=1 bus1=t{i}.4 bus2=t{i}.0 R={p['Rg_dt']} X=0")
            dss.Text.Command(f"edit load.ld{i} enabled=no")
            for ph in range(3):
                dss.Text.Command(f"new load.ld{i}_{ph+1} bus1=t{i}.{ph+1}.4 phases=1 kv={Vph:.4f} kw=0 pf={p['pf_load']} model=1 vminpu=0.7 vmaxpu=1.3")
            gb, ln = f"g{j}", f"line.lvg{j}"
            dss.Text.Command(f"new line.lvg{j} bus1=t{i}.1.2.3.4 bus2=g{j}.1.2.3.4 geometry=lv length={p['lv_len_m']/1000:.4f} units=km rho={p['rho_earth']}")
            dss.Text.Command(f"new reactor.rgg{j} phases=1 bus1=g{j}.4 bus2=g{j}.0 R={p['Rg_garage']} X=0")
        for ph in range(3):
            dss.Text.Command(f"new load.gl{j}_{ph+1} bus1={gb}.{ph+1}.4 phases=1 kv={Vph:.4f} kw=0 pf={pf:.4f} model=1 vminpu=0.7 vmaxpu=1.3")
        gar.append((gb, ln))
    dss.Text.Command(f"set voltagebases=[{p['V_LL_mv']} {Vlv}]")
    dss.Text.Command("calcvoltagebases")
    # index the loads once
    lid = lambda nm: (dss.Loads.Name(nm), dss.Loads.Idx())[1]
    other = []
    for i in range(n):
        if i == F.ig:
            other += [(lid(f"oc{ph+1}"), share[i] * unb[ph]) for ph in range(3)]
        elif mode == "lv" and i in set(sel):
            other += [(lid(f"ld{i}_{ph+1}"), share[i] * unb[ph]) for ph in range(3)]
        else:
            other.append((lid(f"ld{i}"), share[i]))
    gl = [[lid(f"mg{j}")] if mode == "bal" else [lid(f"gl{j}_{ph+1}") for ph in range(3)] for j in range(K)]
    names = dss.Circuit.AllNodeNames()
    mvm = np.array([x.split(".")[0] in set(F.mv_bus_names) for x in names])
    P_mean = cal["P_mean_load_kw"]
    loss = 0.0; vmin = 9.0; Pmax = 0.0; n95 = 0
    In_max = np.zeros(K); Vg_min = np.full(K, 9.0); VUF_max = np.zeros(K); Ilv_loss = np.zeros(K)
    a = np.exp(2j * np.pi / 3)
    for d in range(nd):
        for t in range(96):
            b = P_mean * base[d, t]
            for ix, w in other:
                dss.Loads.Idx(ix); dss.Loads.kW(b * w)
            for j in range(K):
                if mode == "bal":
                    dss.Loads.Idx(gl[j][0]); dss.Loads.kW(float(Pg[j, d, t]))
                else:
                    for ph in range(3):
                        dss.Loads.Idx(gl[j][ph]); dss.Loads.kW(float(Pph[j, d, ph, t]))
            dss.Solution.Solve()
            if not dss.Solution.Converged():
                raise RuntimeError("no convergence")
            v = np.array(dss.Circuit.AllBusMagPu())[mvm].min()
            vmin = min(vmin, v); n95 += v < 0.95
            loss += dss.Circuit.Losses()[0] / 1e3 * 0.25
            Pmax = max(Pmax, -dss.Circuit.TotalPower()[0])
            if mode == "lv" and t >= 24:                              # garage quantities from 18:00 (charging window)
                for j, (gb, ln) in enumerate(gar):
                    dss.Circuit.SetActiveElement(ln)
                    I = np.array(dss.CktElement.Currents()).reshape(-1, 2)
                    In_max[j] = max(In_max[j], np.hypot(*I[3]))
                    Ilv_loss[j] += dss.CktElement.Losses()[0] / 1e3 * 0.25
                    dss.Circuit.SetActiveBus(gb); va = np.array(dss.Bus.VMagAngle()).reshape(-1, 2)
                    V = va[:, 0] * np.exp(1j * np.radians(va[:, 1])); Vp = V[:3] - V[3]
                    Vg_min[j] = min(Vg_min[j], np.abs(Vp).min() / 230.0)
                    V1 = (Vp[0] + a * Vp[1] + a * a * Vp[2]) / 3; V2 = (Vp[0] + a * a * Vp[1] + a * Vp[2]) / 3
                    VUF_max[j] = max(VUF_max[j], 100 * abs(V2) / abs(V1))
    tg_o = np.tan(np.arccos(p["pf_load"])); tg_g = np.tan(np.arccos(pf))
    S1 = np.zeros(n)                                                  # DT loading, most loaded phase in 'lv' mode
    for i in range(n):
        Po = P_mean * share[i] * base
        if mode == "lv" and i in set(sel):
            j = int(np.where(sel == i)[0][0])
            ph = np.stack([Po * unb[k] + Pph[j, :, k, :] for k in range(3)])
            qh = np.stack([Po * unb[k] * tg_o + Pph[j, :, k, :] * tg_g for k in range(3)])
            S1[i] = (3 * np.sqrt(ph ** 2 + qh ** 2)).max() / kva[i]
        else:
            P = Po.copy(); Q = Po * tg_o
            for j in np.where(sel == i)[0]:
                P = P + Pg[j]; Q = Q + Pg[j] * tg_g
            S1[i] = np.sqrt(P ** 2 + Q ** 2).max() / kva[i]
    out = dict(K=K, draw=draw, strategy=s, mode=mode, Vmv_min=vmin, h_below95=n95 * 0.25, loss_MWh=loss / 1e3, Phead_max_kW=Pmax,
               Pg_peak_kW=float(Pg.sum(axis=0).max()), n_dt_over100=int((S1 > 1).sum()), n_dt_over80=int((S1 > 0.8).sum()),
               Sdt_max=float(S1.max()), runtime_s=time.time() - t0)
    if mode == "lv" and K:
        out.update(In_max_A=float(In_max.max()), In_mean_A=float(In_max.mean()), Vgar_min_pu=float(Vg_min.min()),
                   VUF_max_pct=float(VUF_max.max()), n_gar_v90=int((Vg_min < 0.9).sum()), lv_loss_MWh=float(Ilv_loss.sum() / 1e3))
    return out


def jobs():
    J = [(0, 0, "NOEV", "bal")]
    for K in KS:
        for dr in range(DRAWS):
            for s in STRAT:
                for m in ("lv", "bal"):
                    J.append((K, dr, s, m))
    return J


if __name__ == "__main__":
    J = jobs()
    print(len(J), "years", flush=True)
    R = []
    p_out = os.path.join(ROOT, "results", "v2", "multi_garage_lv.csv")
    with Pool(int(os.environ.get("NPROC", 4))) as P:
        for r in P.imap_unordered(year, J):
            R.append(r); pd.DataFrame(R).to_csv(p_out, index=False)
            print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    pd.DataFrame(R).sort_values(["K", "draw", "strategy", "mode"]).to_csv(p_out, index=False)
