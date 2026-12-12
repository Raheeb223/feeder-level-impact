"""Harmonic currents of the garage over the day, from the Simscape charger spectra.

Per charger the current spectrum (rms magnitude and angle relative to its phase voltage, h = 1..50)
is taken from the Simscape single-charger sweeps (results/v2/pq_v2_sweep_spectra.csv):
  charger A (diode bridge): reference 60 V / 48 V chargers versus the cell EMF; magnitudes scale with
            the vehicle's grid power relative to the reference grid power at the same EMF
  charger B (PFC): reference charger versus the power fraction; magnitudes scale with the power
A charger on phase p is rotated by h * phi_p (phi = 0, -120, +120 deg). In every minute of a 15-min
slot the phasors of the chargers that are ON are summed per phase and for the neutral (sum of the
three phases). Diode-bridge chargers follow their duty-cycle pattern, staggered per phase. The 15-min
values are rms aggregates over the minutes. This linear superposition ignores the interaction
through the voltage distortion; it is checked against the full Simscape cluster runs
(validate_superposition).
IEEE 519-2022 Table 2 limits at the garage PCC; IEEE C57.110 factors for the garage DT.
"""
import csv, json, os
import numpy as np
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
H = 50
hh = np.arange(1, H + 1)
PHI = {1: 0.0, 2: -2 * np.pi / 3, 3: 2 * np.pi / 3}


def ieee519(r):
    T = np.array([[4.0, 2.0, 1.5, 0.6, 0.3, 5.0], [7.0, 3.5, 2.5, 1.0, 0.5, 8.0], [10.0, 4.5, 4.0, 1.5, 0.7, 12.0],
                  [12.0, 5.5, 5.0, 2.0, 1.0, 15.0], [15.0, 7.0, 6.0, 2.5, 1.4, 20.0]])
    row = int(np.searchsorted([20, 50, 100, 1000], r, side="right"))
    row = min(row, 4)
    lim = T[row, :5]; tdd = T[row, 5]
    limh = np.full(H, np.inf)
    for k in range(2, H + 1):
        lk = lim[int(np.searchsorted([11, 17, 23, 35, 51], k, side="right"))]
        limh[k - 1] = 0.25 * lk if k % 2 == 0 else lk
    return tdd, limh


class Spectra:
    def __init__(self, root=ROOT):
        path = os.path.join(root, "results", "v2", "pq_v2_sweep_spectra.csv")
        d = defaultdict(dict)
        with open(path) as f:
            for r in csv.DictReader(f):
                key = (r["type"], int(float(r["V"])), round(float(r["Ecell_or_frac"]), 4))
                d[key][int(r["h"])] = (float(r["Irms_A"]), float(r["theta_rad"]), float(r["Pdc_W"]))
        self.ref = {}
        for key, v in d.items():
            I = np.array([v[h][0] for h in hh]); th = np.array([v[h][1] for h in hh])
            self.ref[key] = (I * np.exp(1j * th))
        taper = os.path.join(root, "results", "v2", "pq_v2_taper_both.csv")
        self.Pg = {}
        with open(taper) as f:
            for r in csv.DictReader(f):
                self.Pg[(int(float(r["V"])), round(float(r["Ecell_V"]), 4))] = float(r["Pgrid_W"]) / 1e3
        self.EA = np.array(sorted({k[2] for k in self.ref if k[0] == "A"}))
        self.FB = np.array(sorted({k[2] for k in self.ref if k[0] == "B"}))
        self.PgB = {k[2]: self.ref[k] for k in self.ref if k[0] == "B"}
        self.PB1 = 1.1 / 0.92          # reference charger B grid power at f = 1 (kW), Pdc 1.1 kW

    def unit(self, typ, V, x, pgrid_kw):
        """Complex rms spectrum (H,) of one charger in its own phase reference.
        A: x = cell EMF; B: x = power fraction. Scaled to the charger's grid power pgrid_kw."""
        if typ == "A":
            Vr = 60 if V >= 54 else 48
            E = np.clip(x, self.EA[0], self.EA[-1]); j = min(np.searchsorted(self.EA, E), len(self.EA) - 1)
            i0 = max(j - 1, 0); e0, e1 = self.EA[i0], self.EA[j]
            w = 0.0 if e1 == e0 else (E - e0) / (e1 - e0)
            S = (1 - w) * self.ref[("A", Vr, round(e0, 4))] + w * self.ref[("A", Vr, round(e1, 4))]
            P = (1 - w) * self.Pg[(Vr, round(e0, 4))] + w * self.Pg[(Vr, round(e1, 4))]
            return S * pgrid_kw / P
        f = np.clip(x, self.FB[0], self.FB[-1]); j = min(np.searchsorted(self.FB, f), len(self.FB) - 1)
        i0 = max(j - 1, 0); f0, f1 = self.FB[i0], self.FB[j]
        w = 0.0 if f1 == f0 else (f - f0) / (f1 - f0)
        S = (1 - w) * self.ref[("B", 48, round(f0, 4))] + w * self.ref[("B", 48, round(f1, 4))]
        return S * pgrid_kw / (self.PB1 * (f if f > 0 else 1))


def day_harmonics(SP, veh, sim, nsub=15, minutes=None):
    """Returns per-slot rms harmonic currents of the garage feeder: Iph (T, 3, H) and In (T, H) [A],
    and the max over minutes (very-short-time values) of the per-phase THD numerator."""
    n, T = sim["P"].shape
    Iph = np.zeros((T, 3, H)); In = np.zeros((T, H)); Iph_vs = np.zeros((T, 3, H))
    for t in range(T):
        acc = np.zeros((nsub, 3, H), complex)
        offs = {1: 0, 2: 0, 3: 0}
        for i, v in enumerate(veh):
            if sim["P"][i, t] <= 0:
                continue
            soc = sim["soc"][i, t]
            if v.charger == "A":
                m = int(sim["onm"][i, t])
                if m <= 0:
                    continue
                pg = sim["Pon"][i, t]
                S = SP.unit("A", v.V, float(v.ecell(soc)), pg)
                hm = getattr(v, "hmod", None)          # design diversity (revision), absent by default
                if hm is not None:
                    S = S * hm
                mins = (offs[v.phase] + np.arange(m)) % nsub; offs[v.phase] += m
            else:
                pg = sim["P"][i, t]
                f = pg * v.eta_ch(soc) / v.Pdc
                S = SP.unit("B", v.V, float(f), pg); mins = np.arange(nsub)
            rot = np.exp(1j * hh * PHI[v.phase])
            acc[mins, v.phase - 1, :] += S * rot
        neu = acc.sum(axis=1)
        Iph[t] = np.sqrt((np.abs(acc) ** 2).mean(axis=0))
        In[t] = np.sqrt((np.abs(neu) ** 2).mean(axis=0))
        Iph_vs[t] = np.abs(acc).max(axis=0)
        if minutes is not None:              # (revision) 1-min values: harmonic numerator per phase, neutral harmonic
            minutes[0][t] = np.sqrt((np.abs(acc[:, :, 1:]) ** 2).sum(axis=2))
            minutes[1][t] = np.sqrt((np.abs(neu[:, 1:]) ** 2).sum(axis=1))
            minutes[2][t] = np.abs(acc[:, :, 0])
    return Iph, In, Iph_vs


def pq_indices(Iph, In, IL, Isc, Zsrc, Zn, V1=230.0):
    """TDD per phase and slot (% of IL), individual harmonics (% of IL), THDv at the garage bus.
    Zsrc(h), Zn(h): complex phase-path and neutral-path impedances (ohm) at harmonic h."""
    Ih = Iph[:, :, 1:]
    TDD = np.sqrt((Ih ** 2).sum(axis=2)) / IL * 100
    ind = Iph / IL * 100
    Vh = np.abs(Iph[:, :, 1:] * Zsrc[None, None, 1:]) + np.abs(In[:, None, 1:] * Zn[None, None, 1:])
    THDv = np.sqrt((Vh ** 2).sum(axis=2)) / V1 * 100
    tdd_lim, limh = ieee519(Isc / IL)
    return dict(TDD=TDD, ind=ind, THDv=THDv, tdd_lim=tdd_lim, limh=limh, IscIL=Isc / IL)


def impedances(root=ROOT):
    J = json.load(open(os.path.join(root, "results", "v2", "garage_pcc.json")))
    Vlv = 415.0
    zhv = complex(*J["z_hv_ohm"]) * (Vlv / 11e3) ** 2
    Zb = Vlv ** 2 / (J["dt_kVA"] * 1e3)
    Rt, Xt = J["dt_Rpct"] / 100 * Zb, J["dt_Xpct"] / 100 * Zb
    Rl, Xl = J["lv_branch_R_ohm"], J["lv_branch_L_H"] * 2 * np.pi * 50
    Zsrc = zhv.real + Rt + Rl + 1j * hh * (zhv.imag + Xt + Xl)
    Zn = Rl + 1j * hh * Xl
    Zdt = zhv.real + Rt + 1j * hh * (zhv.imag + Xt)        # up to the DT LV terminals
    return Zsrc, Zn, J, Zdt


def validate_superposition(root=ROOT):
    """Compare the linear superposition of single-charger spectra with the Simscape cluster runs
    (all chargers ON at their design point). Writes results/v2/superposition_check.csv."""
    import garage_model as G
    SP = Spectra(root)
    cl = {}
    with open(os.path.join(root, "results", "v2", "pq_v2_cluster_spectra.csv")) as f:
        rows = list(csv.DictReader(f))
    out = []
    cases = {"A_N10": G.make_garage(0, n_li=0, charger="A"), "B_N10": G.make_garage(0, n_li=0, charger="B"),
             "MIX_N10": G.make_garage(0), "A_N20": G.make_garage(0, n=20, n_li=0, charger="A"),
             "B_N20": G.make_garage(0, n=20, n_li=0, charger="B")}
    for name, veh in cases.items():
        n = len(veh)
        Ecell = 2.15
        soc = np.interp(Ecell, G.PV.v("taper_e"), G.PV.v("taper_soc"))
        sim = dict(P=np.zeros((n, 1)), Pon=np.zeros((n, 1)), onm=np.full((n, 1), 15), soc=np.full((n, 2), soc))
        for i, v in enumerate(veh):
            # design point of the Simscape cluster run: charger A at the design EMF on this network
            # (voltage-dependent power from the EMF sweep), charger B at its rated DC power
            pg = float(v.pgrid_max(soc)) if v.charger == "A" else v.Pdc / G.PV.v("etaCh_B")
            sim["P"][i, 0] = pg; sim["Pon"][i, 0] = pg
            if v.chem == "LI":
                sim["soc"][i, 0] = 0.5
        Iph, In, _ = day_harmonics(SP, veh, sim)
        for ph in range(3):
            sl = np.array([float(r[f"{name}_ph{ph+1}"]) for r in rows]) / np.sqrt(2)
            sup = Iph[0, ph]
            for h in (1, 3, 5, 7, 9):
                out.append([name, ph + 1, h, sl[h - 1], sup[h - 1]])
        sln = np.array([float(r[f"{name}_In"]) for r in rows]) / np.sqrt(2)
        for h in (1, 3, 9):
            out.append([name, "N", h, sln[h - 1], In[0, h - 1]])
    with open(os.path.join(root, "results", "v2", "superposition_check.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["case", "phase", "h", "simscape_A", "superposition_A"]); w.writerows(out)
    return out
