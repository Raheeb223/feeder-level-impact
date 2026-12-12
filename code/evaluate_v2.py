"""Year-long evaluation of a garage case under one charging strategy:
behaviour + planner (garage_model) -> OpenDSS feeder power flow (feeder_dss) -> harmonic currents
(harmonics_v2) -> IEEE C57.91/C57.110 thermal ageing of the garage DT (thermal) -> indices.

Base load: hourly 2023 PGCB shape x calibrated mean feeder load, allocated to the DTs by kVA. Each
simulated window runs from 12:00 of day d to 12:00 of day d+1. Planners see a forecast of the garage
DT's other load: the same hours one week earlier (seasonal naive), split over phases by lv_unbalance.
"""
import json, os, time
import numpy as np
import params_v2 as PV
import garage_model as G
from feeder_dss import Feeder, ROOT
from harmonics_v2 import Spectra, day_harmonics, ieee519, impedances
from thermal import thermal, harmonic_loss_factor, dt_params

DT = 0.25; T = 96


def load_inputs(root=ROOT):
    D = np.loadtxt(os.path.join(root, "data", "base_profile_2023.csv"), delimiter=",")
    Tm = np.loadtxt(os.path.join(root, "data", "dhaka_temp.csv"), delimiter=",")
    return D / D.mean(), Tm


def window(X, d):
    """96-step window 12:00 day d -> 12:00 day d+1 (hourly values held for 4 steps)."""
    nd = X.shape[0]
    h = np.r_[X[d, 12:], X[(d + 1) % nd, :12]]
    return np.repeat(h, 4)


def dpf_from_simscape(root=ROOT):
    import csv
    p = os.path.join(root, "results", "v2", "pq_v2_clusters.csv")
    with open(p) as f:
        r = {row["Case"]: row for row in csv.DictReader(f)}
    return {"A": float(r["A_N10"]["DPF"]), "B": float(r["B_N10"]["DPF"])}


class Evaluator:
    def __init__(self, root=ROOT, n=None, n_li=None, charger="native", g=0, other_scale=1.0,
                 feeder_kw=None, phases=None, P_mean=None, **feeder_ov):
        self.root = root
        self.veh = G.make_garage(g, n=n, n_li=n_li, charger=charger, phases=phases)
        self.n = len(self.veh)
        self.F = Feeder(root, n_ev=self.n, ev_phase=[v.phase for v in self.veh], **feeder_ov)
        cal = json.load(open(os.path.join(root, "results", "v2", "feeder_calibration.json")))
        self.P_mean = P_mean if P_mean else cal["P_mean_load_kw"]
        self.F.set_base(self.P_mean)
        self.Dn, self.Tm = load_inputs(root)
        self.nd = self.Dn.shape[0]
        self.beh = G.behaviour(self.veh, self.nd, g)
        self.SP = Spectra(root)
        self.Zsrc, self.Zn, self.J, self.Zdt = impedances(root)
        self.dpf = dpf_from_simscape(root)
        self.other_scale = other_scale
        self.tr = dt_params()
        self.IR = self.F.kva_g * 1e3 / (np.sqrt(3) * PV.v("V_LL_lv") * 1e3)    # DT rated current (A)
        self.unb = np.array(self.F.unb)
        self.share_g = self.F.share[self.F.ig]

    def other_load(self, d):
        """Garage-DT other customers' load per phase (kW): actual and planners' forecast (one week earlier)."""
        k = self.P_mean * self.share_g * self.other_scale
        act = k * window(self.Dn, d)[None, :] * self.unb[:, None]
        fc = k * window(self.Dn, (d - 7) % self.nd)[None, :] * self.unb[:, None]
        if "bg_perfect" in PV.PAR and PV.v("bg_perfect"):      # sensitivity: planners know tonight's load
            fc = act.copy()
        if "fsig_K" in PV.PAR:
            # (revision) feeder-level signal: the planner also sees the expected load of all K garages on the
            # feeder one week earlier (mean garage profile of the replicate ML runs), scaled to this DT's share
            if not hasattr(self, "_gprof"):
                self._gprof = np.load(os.path.join(self.root, "results", "v2", "r3_mean_garage_profile.npy"))
            fc = fc + PV.v("fsig_K") * self.share_g * self._gprof[(d - 7) % self.nd][None, :] / 3.0
        return act, fc

    def set_harmonic_diversity(self, seed, angle_only=False):
        """Phase-angle diversity between diode-bridge chargers (revision): every charger A gets the spectral
        shape of one of the 300 Latin-hypercube designs (results/v2/charger_diversity.npz), drawn at random among
        the designs with its pack voltage. The modifier r(h) = [X_j(h)/|X_j(1)|] / [X_0(h)/|X_0(1)|] (design j
        against the reference design, both at the design EMF) multiplies the reference spectrum, so magnitudes and
        angles differ between chargers while the operating-point dependence of the reference sweep is kept."""
        Z = np.load(os.path.join(self.root, "results", "v2", "charger_diversity.npz"))
        rs = np.random.default_rng([77, int(seed)])
        self.hdiv = []
        for v in self.veh:
            if v.charger != "A":
                continue
            Vr = 60 if v.V >= 54 else 48
            idx = np.flatnonzero(Z["V"] == Vr)
            j = int(rs.choice(idx))
            r = Z["r"][j]                       # (50,) complex, r(1) = 1
            v.hmod = r / np.abs(r) if angle_only else r      # angle_only: same magnitudes as the reference
            self.hdiv.append(j)

    def run(self, strategy, forecast=None, days=None, store_profiles=False, online=None):
        """online: optional forecaster (ml_online.Online) that fills forecast[:, d] before each night from the
        history of THIS run (revision: censoring of the metered history)."""
        days = range(self.nd) if days is None else days
        soc = np.ones(self.n)
        dpf = np.array([self.dpf[v.charger] for v in self.veh])
        rec = []; prof = []
        hh = np.arange(1, 51)
        U_prev = np.zeros(self.n)                # per-vehicle shortfall at the previous plug-out (grid kWh)
        for d in days:
            base = window(self.Dn, d); th = window(self.Tm, d)
            act, fc = self.other_load(d)
            if strategy == "NOEV":
                sim = dict(P=np.zeros((self.n, T)), onm=np.zeros((self.n, T), int), Pon=np.zeros((self.n, T)),
                           soc=np.ones((self.n, T + 1)), E_need=np.zeros(self.n), E_del=np.zeros(self.n),
                           unserved_kwh=np.zeros(self.n), soc_end=np.ones(self.n))
            else:
                if online is not None:
                    online.before(d, soc, forecast)
                sim = G.simulate_day(self.veh, self.beh, d, strategy, soc, fc, th, forecast)
                if online is not None:
                    online.after(d, sim)
                soc = sim["soc_end"]
            # shortfall counted once: only the growth of a vehicle's shortfall since its previous plug-out
            U = sim["unserved_kwh"]; ND_new = float(np.maximum(U - U_prev, 0.0).sum()); U_prev = U.copy()
            socd = sim["soc_end"]
            net = self.F.run_day(base, sim["P"], dpf, self.other_scale)
            mins = (np.zeros((T, 15, 3)), np.zeros((T, 15)), np.zeros((T, 15, 3)))
            Iph, In, Ivs = day_harmonics(self.SP, self.veh, sim, minutes=mins)
            # DT phase currents: fundamental from OpenDSS, harmonics (h >= 2) from the garage
            I1 = net["Idt_ph"]                                   # (T, 3) A
            Ihm = Iph[:, :, 1:]                                  # (T, 3, 49)
            Irms2 = I1 ** 2 + (Ihm ** 2).sum(axis=2)
            K2 = Irms2 / self.IR ** 2
            r = np.concatenate([np.ones((T, 3, 1)), Ihm / np.maximum(I1[:, :, None], 1e-6)], axis=2)
            FHL, FHLS = harmonic_loss_factor(r.reshape(-1, 50).T, hh)
            FHL = FHL.reshape(T, 3); FHLS = FHLS.reshape(T, 3)
            tr = self.tr
            ellTO = (K2 * (1 + FHL * tr["PEC_R"] + FHLS * tr["POSL_R"]) / (1 + tr["PEC_R"] + tr["POSL_R"])).mean(axis=1)
            ellH = (K2 * (1 + FHL * tr["PEC_R"]) / (1 + tr["PEC_R"])).max(axis=1)
            thH, FEQA, thTO = thermal(ellTO[None, :], ellH[None, :], th, DT, tr)
            # garage feeder: fundamental phase current and harmonic numerator per slot
            Ig1 = Iph[:, :, 0]; Inum = np.sqrt((Ihm ** 2).sum(axis=2))
            In_tot = np.sqrt(net["Ilv_n"] ** 2 + (In[:, 1:] ** 2).sum(axis=1))
            Vh = np.abs(Iph[:, :, 1:] * self.Zsrc[None, None, 1:]) + np.abs(In[:, None, 1:] * self.Zn[None, None, 1:])
            THDv = np.sqrt((Vh ** 2).sum(axis=2)) / 230.0 * 100          # garage bus, upper bound (|.|+|.|)
            # DT LV terminals: the garage harmonic currents through source + DT impedance
            Vdt = np.abs(Iph[:, :, 1:] * self.Zdt[None, None, 1:])
            THDv_dt = np.sqrt((Vdt ** 2).sum(axis=2)) / 230.0 * 100
            Pg = sim["P"].sum(axis=0)
            rec.append(dict(
                day=d, E_need=sim["E_need"].sum(), E_del=sim["E_del"].sum(), unserved=sim["unserved_kwh"].sum(),
                n_unserved=int((sim["unserved_kwh"] > 0.1).sum()), ND_new=ND_new,
                n_soc90=int((socd < 0.9).sum()), n_soc80=int((socd < 0.8).sum()), soc_dep_min=float(socd.min()),
                Pg_peak=Pg.max(), Pg_mean=Pg.mean(),
                Vgar_min=net["Vgar_pn"].min() / 230.0, Vgar_p1=np.percentile(net["Vgar_pn"], 1) / 230.0,
                VUF_max=net["VUF_gar"].max(), Vmv_min=net["Vmv_min"].min(), Vmv_gdt_min=net["Vmv_gdt"].min(),
                Sdt_max=net["Sdt_kva"].max() / self.F.kva_g, K_maxph=np.sqrt(K2.max()),
                In_lv_max=In_tot.max(), In_dt_max=net["Idt_n"].max(),
                Ploss_kwh=net["Ploss_kw"].sum() * DT, Plv_loss_kwh=net["Plv_loss_kw"].sum() * DT,
                Phead_max=net["Phead_kw"].max(), thH_max=thH.max(), thTO_max=thTO.max(), FEQA=float(FEQA[0]),
                FHL_max=FHL.max(), THDv_max=THDv.max(), THDv_dt_max=THDv_dt.max(), Tamb_max=th.max()))
            prof.append(dict(Ig1=Ig1.astype(np.float32), Inum=Inum.astype(np.float32),
                             I3=Iph[:, :, 2].astype(np.float32), I5=Iph[:, :, 4].astype(np.float32),
                             Pg=Pg.astype(np.float32), base=base.astype(np.float32), th=th.astype(np.float32),
                             Idt1=I1.astype(np.float32), Inh=np.sqrt((In[:, 1:] ** 2).sum(axis=1)).astype(np.float32),
                             In3=In[:, 2].astype(np.float32), Inn=In_tot.astype(np.float32),
                             Inum_m=mins[0].astype(np.float32), Inh_m=mins[1].astype(np.float32),
                             Pph=np.stack([sim["P"][[v.phase == ph for v in self.veh]].sum(axis=0) for ph in (1, 2, 3)]).astype(np.float32),
                             Pveh=sim["P"].astype(np.float32) if store_profiles else None))
        return rec, prof

    def pq_year(self, prof, days):
        """IEEE 519 statistics at the garage PCC. IL = mean of the monthly maxima of the 15-min fundamental
        garage current (phase average). TDD per slot per phase; weekly 95th / 99th percentiles."""
        Ig1 = np.stack([p["Ig1"] for p in prof]).mean(axis=2)           # (nd, T)
        Inum = np.stack([p["Inum"] for p in prof])                       # (nd, T, 3)
        month = np.array([min(int(d * 12 / self.nd), 11) for d in days])
        mx = [Ig1[month == m].max() for m in range(12) if (month == m).any()]
        IL = float(np.mean(mx)) if mx else np.nan
        Isc = self.J["Isc_pcc_A"]
        tdd_lim, limh = ieee519(Isc / IL) if IL > 0 else (np.nan, None)
        TDD = Inum / IL * 100 if IL > 0 else np.zeros_like(Inum)
        I3 = np.stack([p["I3"] for p in prof]) / IL * 100 if IL > 0 else np.zeros_like(Inum)
        wk = np.array(days) // 7
        Pg = np.stack([p["Pg"] for p in prof])
        p95 = []; p99 = []; c95 = []; i3p95 = []
        for w in np.unique(wk):
            x = TDD[wk == w].max(axis=2).ravel()          # worst phase, every 15-min interval of the week
            on = Pg[wk == w].ravel() > 0
            p95.append(np.percentile(x, 95)); p99.append(np.percentile(x, 99))
            c95.append(np.percentile(x[on], 95) if on.any() else 0.0)
            i3p95.append(np.percentile(I3[wk == w].max(axis=2).ravel(), 95))
        return dict(IL_A=IL, Isc_A=Isc, IscIL=Isc / IL if IL > 0 else np.nan, TDD_lim=tdd_lim,
                    TDD_week_p95_max=float(np.max(p95)), TDD_week_p99_max=float(np.max(p99)),
                    TDD_charging_p95_max=float(np.max(c95)),
                    I3_week_p95_max=float(np.max(i3p95)), I3_lim=float(limh[2]) if limh is not None else np.nan,
                    TDD_ok=bool(np.max(p95) <= tdd_lim and np.max(p99) <= 1.5 * tdd_lim),
                    I3_ok=bool(limh is not None and np.max(i3p95) <= limh[2]), **self.pq_dtbus(prof, days, Inum, wk),
                    **self.pq_extra(prof, days, Inum, wk, IL, tdd_lim))

    def pq_extra(self, prof, days, Inum, wk, IL, lim):
        """(revision) absolute harmonic currents, TDD with I_L = nameplate demand of the chargers, and 1-min
        values instead of 15-min values for the weekly percentiles."""
        if "Inh" not in prof[0] or not IL > 0:
            return {}
        Inh = np.stack([p["Inh"] for p in prof]); In3 = np.stack([p["In3"] for p in prof])
        Inn = np.stack([p["Inn"] for p in prof])
        Pn = np.array([float(v.pgrid_max(0.0)) for v in self.veh])
        ph = np.array([v.phase for v in self.veh])
        IL_np = max(Pn[ph == q].sum() for q in (1, 2, 3)) * 1e3 / 230.0          # most loaded phase, nameplate
        m = np.stack([p["Inum_m"] for p in prof])                                 # (nd, T, 15, 3)
        x = Inum.max(axis=2)
        p95 = lambda a: float(np.max([np.percentile(a[wk == w].ravel(), 95) for w in np.unique(wk)]))
        p99 = lambda a: float(np.max([np.percentile(a[wk == w].ravel(), 99) for w in np.unique(wk)]))
        mm = m.max(axis=3)                                                        # worst phase, every minute
        return dict(Ih_ph_A_p95=p95(x), Ih_ph_A_max=float(x.max()), Ih_n_A_p95=p95(Inh), Ih_n_A_max=float(Inh.max()),
                    I3_n_A_max=float(In3.max()), In_tot_p95=p95(Inn), In_tot_p99=p99(Inn),
                    IL_nameplate_A=float(IL_np), TDD_np_week_p95_max=100 * p95(x) / IL_np,
                    TDD_1min_week_p95_max=100 * p95(mm) / IL, TDD_1min_week_p99_max=100 * p99(mm) / IL,
                    TDD_1min_max=100 * float(mm.max()) / IL)

    def pq_dtbus(self, prof, days, Inum, wk):
        """Sensitivity (revision): IEEE 519 with the PCC at the DT LV bus, shared with the other customers.
        IL = mean of the monthly maxima of the 15-min DT fundamental current (phase average, garage plus other
        customers); harmonic currents = those of the garage (the other customers are taken as sinusoidal, so
        the TDD is the garage's contribution); I_SC at the DT LV terminals (source + DT, without the LV line)."""
        if "Idt1" not in prof[0]:
            return {}
        I1 = np.stack([p["Idt1"] for p in prof]).mean(axis=2)            # (nd, T)
        month = np.array([min(int(d * 12 / self.nd), 11) for d in days])
        IL = float(np.mean([I1[month == m].max() for m in range(12) if (month == m).any()]))
        J = self.J; Vlv = 415.0
        zp = complex(*J["z_pcc_ohm"]); zbr = complex(J["lv_branch_R_ohm"], 2 * np.pi * 50 * J["lv_branch_L_H"])
        Isc = Vlv / np.sqrt(3) / abs(zp - zbr)
        lim, limh = ieee519(Isc / IL)
        TDD = Inum / IL * 100
        I3 = np.stack([p["I3"] for p in prof]) / IL * 100
        p95 = [np.percentile(TDD[wk == w].max(axis=2).ravel(), 95) for w in np.unique(wk)]
        p99 = [np.percentile(TDD[wk == w].max(axis=2).ravel(), 99) for w in np.unique(wk)]
        i3 = [np.percentile(I3[wk == w].max(axis=2).ravel(), 95) for w in np.unique(wk)]
        return dict(dtbus_IL_A=IL, dtbus_Isc_A=float(Isc), dtbus_IscIL=float(Isc / IL), dtbus_TDD_lim=float(lim),
                    dtbus_TDD_week_p95_max=float(np.max(p95)), dtbus_TDD_week_p99_max=float(np.max(p99)),
                    dtbus_TDD_ok=bool(np.max(p95) <= lim and np.max(p99) <= 1.5 * lim),
                    dtbus_I3_week_p95_max=float(np.max(i3)), dtbus_I3_lim=float(limh[2]),
                    dtbus_I3_ok=bool(np.max(i3) <= limh[2]))


def summarise(rec, pq=None):
    k = rec[0].keys()
    A = {key: np.array([r[key] for r in rec]) for key in k}
    s = dict(days=len(rec), E_need_MWh=A["E_need"].sum() / 1e3, E_del_MWh=A["E_del"].sum() / 1e3,
             unserved_kWh=A["unserved"].sum(), unserved_pct=100 * A["unserved"].sum() / max(A["E_need"].sum(), 1e-9),
             nights_unserved=int(A["n_unserved"].sum()), Pg_peak_kW=A["Pg_peak"].max(), Pg_peak_mean=A["Pg_peak"].mean(),
             Vgar_min_pu=A["Vgar_min"].min(), Vgar_p1_pu=np.percentile(A["Vgar_p1"], 1), VUF_max_pct=A["VUF_max"].max(),
             VUF_p95_pct=np.percentile(A["VUF_max"], 95), Vmv_min_pu=A["Vmv_min"].min(), Vmv_gdt_min_pu=A["Vmv_gdt_min"].min(),
             Sdt_max_pu=A["Sdt_max"].max(), Sdt_max_mean=A["Sdt_max"].mean(), K_maxph=A["K_maxph"].max(),
             In_lv_max_A=A["In_lv_max"].max(), In_dt_max_A=A["In_dt_max"].max(),
             Ploss_MWh=A["Ploss_kwh"].sum() / 1e3, Plv_loss_kWh=A["Plv_loss_kwh"].sum(),
             Phead_max_kW=A["Phead_max"].max(), thH_max_C=A["thH_max"].max(),
             ageing_h_per_yr=A["FEQA"].sum() * 24 * 365 / len(rec), THDv_max_pct=A["THDv_max"].max(),
             THDv_dt_max_pct=A["THDv_dt_max"].max(), FHL_max=A["FHL_max"].max())
    if "ND_new" in A:
        s.update(ND_kWh=A["ND_new"].sum(), mornings_soc90=int(A["n_soc90"].sum()),
                 mornings_soc80=int(A["n_soc80"].sum()), soc_dep_min=A["soc_dep_min"].min())
    if pq:
        s.update(pq)
    return s


if __name__ == "__main__":
    t0 = time.time()
    ev = Evaluator()
    rec, prof = ev.run("UNC", days=range(14))
    print("14 days UNC in %.1f s" % (time.time() - t0))
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in summarise(rec, ev.pq_year(prof, range(14))).items()}, indent=0, default=float))
