"""Ten-vehicle E3W garage: vehicles, daily behaviour, charging physics and charging strategies.

Time window: 12:00 of day d to 12:00 of day d+1, 96 steps of 15 min (hour h = 12 + 0.25 t).

Charging physics (per vehicle):
  lead-acid  P_dc,max(SOC) = P_dc,rated * g(E(SOC)) / g(E_design). E(SOC) is the cell EMF curve
             (params taper_soc/taper_e). g(E) is the DC power of the diode-bridge charger versus the
             battery EMF from the Simscape EMF sweep, so the taper comes from the circuit model.
  Li-ion     CC-CV: P_dc = P_dc,rated up to SOC_cv, then linear to li_p_end * P_dc,rated at SOC = 1.
  grid power P_grid = P_dc / eta_ch. Charger A (diode bridge): eta(E) from the Simscape sweep.
             Charger B (PFC): constant eta.
  SOC rises by P_dc * eta_bat * dt / C, with C = V * Ah * SOH / 1000 kWh. Charging stops at SOC = 1
             (automatic cut-off).
Controllability: charger A can only be switched (duty cycle per 15-min slot, smart relay).
Charger B takes a continuous power set-point. Both are planned as the average power per slot.

Strategies:
  UNC    uncontrolled: full power from plug-in
  TIMER  start t_timer h after plug-in
  TOU    start at the end of the tariff peak (23:00), or at plug-in if later
  RAND   start drawn uniformly so that a full charge still ends by the assumed plug-out
  VF     valley filling of the garage-DT load, LP/MPC, non-ML information
  TA     transformer-aware LP/MPC: temperature-weighted sum over phases of the squared DT phase
         loading (proportional to the winding I2R loss driving the hot spot), non-ML information
  HIST   TA with statistical forecasts from the vehicle's last 7 nights (mean + normal quantile), no ML
  ML     TA with ML forecasts (energy quantile q_E, plug-out quantile q_dep): the proposed method
  ORACLE TA with perfect information (upper bound on what forecasting can achieve)
Information sets: non-ML planners use the nameplate capacity, the noisy plug-in SOC estimate and the
fixed plug-out dep_naive. ORACLE knows the true energy, plug-out and SOC.
"""
import csv, os
from dataclasses import dataclass
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import params_v2 as PV

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DT = 0.25
T = 96
T0 = 12.0
SEED = 20261129
NSUB = 15                      # 1-min sub-steps inside a slot (realisation)
STRATS = ["UNC", "TIMER", "TOU", "RAND", "VF", "TA", "HIST", "ML", "ORACLE"]


def _taper_table(root=ROOT):
    """Charger-A EMF sweep (Simscape): per-cell EMF -> DC power and efficiency, per pack voltage.
    v2 sweep (results/v2/pq_v2_taper_both.csv): reference chargers designed for 900 W DC at the design
    EMF and nominal 230 V, simulated on the garage DT at its night-time voltage. The DC power is used
    in ABSOLUTE terms (relative to the 900 W design), so the higher-than-nominal LV voltage of the
    feeder raises the power of these unregulated chargers. Falls back to the v1 sweep (relative)."""
    p2 = os.path.join(root, "results", "v2", "pq_v2_taper_both.csv")
    out = {}
    if os.path.exists(p2):
        with open(p2) as f:
            rows = list(csv.DictReader(f))
        for V in (48, 60):
            r = [x for x in rows if int(float(x["V"])) == V]
            E = np.array([float(x["Ecell_V"]) for x in r]); Pb = np.array([float(x["Pbattery_W"]) for x in r])
            Pg = np.array([float(x["Pgrid_W"]) for x in r])
            out[V] = dict(E=E, Pdc=Pb, eta=Pb / Pg, ref=900.0, src="v2")
        return out
    with open(os.path.join(root, "results", "pq_taper.csv")) as f:
        rows = list(csv.DictReader(f))
    E = np.array([float(r["Ecell_V"]) for r in rows])
    Pg = np.array([float(r["Pgrid_W"]) for r in rows]); Pb = np.array([float(r["Pbattery_W"]) for r in rows])
    g0 = np.interp(PV.v("Ecell_design"), E, Pb)
    for V in (48, 60):
        out[V] = dict(E=E, Pdc=Pb, eta=Pb / Pg, ref=g0, src="v1")
    return out


TAPER = _taper_table()


def tn(rs, mu, sd, lo, hi, size=None):
    x = rs.normal(mu, sd, size)
    x = np.atleast_1d(x)
    bad = (x < lo) | (x > hi)
    while bad.any():
        x[bad] = rs.normal(mu, sd, bad.sum()); bad = (x < lo) | (x > hi)
    return x if size is not None else float(x[0])


@dataclass
class Vehicle:
    k: int
    V: float
    chem: str          # 'LA' | 'LI'
    charger: str       # 'A' | 'B'
    Ah: float
    SOH: float
    Pdc: float         # kW, rated DC power
    eta_bat: float
    phase: int         # 1..3
    mu_arr: float
    mu_dep: float
    mu_dod: float

    @property
    def C(self):        # usable capacity, kWh
        return self.V * self.Ah * self.SOH / 1000.0

    @property
    def C_nom(self):    # nameplate capacity, kWh (what the operator knows)
        return self.V * self.Ah / 1000.0

    # ---------------- physics ----------------
    def ecell(self, soc):
        return np.interp(soc, PV.v("taper_soc"), PV.v("taper_e"))

    def pdc_max(self, soc):
        soc = np.clip(soc, 0, 1)
        if self.chem == "LA":
            tp = TAPER[60 if self.V >= 54 else 48]
            g = np.interp(self.ecell(soc), tp["E"], tp["Pdc"])
            if self.charger == "A":          # unregulated: absolute power on this network
                return self.Pdc * g / tp["ref"]
            # PFC charger on a lead-acid pack: same EMF-dependent shape, scaled to the rated power
            return self.Pdc * g / np.interp(PV.v("Ecell_design"), tp["E"], tp["Pdc"])
        scv, pe = PV.v("li_soc_cv"), PV.v("li_p_end")
        return self.Pdc * np.where(soc <= scv, 1.0, 1.0 - (1 - pe) * (soc - scv) / (1 - scv))

    def eta_ch(self, soc):
        if self.charger == "A":
            tp = TAPER[60 if self.V >= 54 else 48]
            e = np.interp(self.ecell(np.clip(soc, 0, 1)), tp["E"], tp["eta"])
            # sensitivity: losses of conventional iron-core chargers (key absent by default)
            return e * PV.v("etaA_max") / max(tp["eta"]) if "etaA_max" in PV.PAR else e
        return PV.v("etaCh_B") + 0 * np.asarray(soc, float)

    def pgrid_max(self, soc):
        return self.pdc_max(soc) / self.eta_ch(soc)

    def eta_nom(self):
        """Nominal grid-to-stored efficiency used by planners (charger mid-range)."""
        return float(self.eta_ch(0.5)) * self.eta_bat

    def energy_to_full(self, soc, C=None):
        """Grid kWh to bring the battery from soc to 1 (exact integration over SOC)."""
        C = self.C if C is None else C
        s = np.linspace(min(max(soc, 0), 1), 1, 41)
        return float(np.trapezoid(1.0 / (self.eta_ch(s) * self.eta_bat), s) * C)

    def concave_segments(self, C_plan):
        """Upper concave hull of P_grid,max(SOC) as lines a_j + b_j SOC (LP taper constraint)."""
        s = np.linspace(0, 1, 21); p = self.pgrid_max(s)
        hull = [0]
        for i in range(1, len(s)):
            hull.append(i)
            while len(hull) >= 3:
                i0, i1, i2 = hull[-3], hull[-2], hull[-1]
                cross = (s[i1] - s[i0]) * (p[i2] - p[i0]) - (p[i1] - p[i0]) * (s[i2] - s[i0])
                if cross >= 0:            # middle point below the chord -> not concave
                    hull.pop(-2)
                else:
                    break
        segs = []
        for i0, i1 in zip(hull[:-1], hull[1:]):
            b = (p[i1] - p[i0]) / (s[i1] - s[i0]); a = p[i0] - b * s[i0]
            segs.append((a, b))
        return segs


def make_garage(g=0, n=None, n_li=None, charger="native", phases=None, root=ROOT):
    """Persistent vehicle attributes of garage instance g (g = 0 is the main case-study garage)."""
    n = PV.v("n_ev") if n is None else n
    n_li = PV.v("n_li") if n_li is None else n_li
    rs = np.random.default_rng([SEED, g, 1])
    n60 = int(round(n * PV.v("share60V")))
    V = np.array([60.0] * n60 + [48.0] * (n - n60)); rs.shuffle(V)
    chem = np.array(["LI"] * n_li + ["LA"] * (n - n_li)); rs.shuffle(chem)
    lo, hi = PV.v("Ah_range")
    vehicles = []
    a_mu, a_sd, a_lo, a_hi = PV.v("arr_pop"); d_mu, d_sd, d_lo, d_hi = PV.v("dep_pop")
    m_mu, m_sd, m_lo, m_hi = PV.v("DoD_pop")
    a_b = np.sqrt(a_sd ** 2 - PV.v("arr_sd_within") ** 2)
    d_b = np.sqrt(d_sd ** 2 - PV.v("dep_sd_within") ** 2)
    m_b = np.sqrt(m_sd ** 2 - PV.v("DoD_sd_within") ** 2)
    for k in range(n):
        c = chem[k]
        soh = PV.v("SOH_LA") if c == "LA" else PV.v("SOH_LI")
        pdc = PV.v("Pdc_LA") if c == "LA" else PV.v("Pdc_LI")
        ch = ("A" if c == "LA" else "B") if charger == "native" else charger
        vehicles.append(Vehicle(
            k=k, V=float(V[k]), chem=str(c), charger=ch, Ah=float(rs.uniform(lo, hi)),
            SOH=float(rs.uniform(*soh)), Pdc=float(rs.uniform(*pdc)),
            eta_bat=PV.v("etaBat_LA") if c == "LA" else PV.v("etaBat_LI"),
            phase=int(phases[k]) if phases is not None else k % 3 + 1,
            mu_arr=tn(rs, a_mu, a_b, a_lo + 0.5, a_hi - 0.5), mu_dep=tn(rs, d_mu, d_b, d_lo + 0.5, d_hi - 0.5),
            mu_dod=tn(rs, m_mu, m_b, m_lo + 0.1, m_hi - 0.03)))
    return vehicles


def behaviour(veh, nDays, g=0):
    """Daily plug-in/plug-out times, depth of discharge and SOC-estimate noise (common random numbers
    for all strategies). Returns dict of (n, nDays) arrays."""
    rs = np.random.default_rng([SEED, g, 2])
    n = len(veh)
    a_lo, a_hi = PV.v("arr_pop")[2:]; d_lo, d_hi = PV.v("dep_pop")[2:]; m_lo, m_hi = PV.v("DoD_pop")[2:]
    arr = np.zeros((n, nDays)); dep = np.zeros((n, nDays)); dod = np.zeros((n, nDays))
    rho = PV.v("DoD_rho"); sw = PV.v("DoD_sd_within")
    for i, v in enumerate(veh):
        arr[i] = tn(rs, v.mu_arr, PV.v("arr_sd_within"), a_lo, a_hi, nDays)
        dep[i] = tn(rs, v.mu_dep, PV.v("dep_sd_within"), d_lo, d_hi, nDays)
        e = 0.0
        for d in range(nDays):
            e = rho * e + np.sqrt(1 - rho ** 2) * rs.normal(0, sw)
            dod[i, d] = np.clip(v.mu_dod + e, m_lo, m_hi)
    # behaviour-shift tests only (shift_cases.py; the keys are absent from the default parameter set)
    if "regime" in PV.PAR:                    # (day, plug-in shift h, plug-out shift h) from that day on
        d0, da, dd = PV.v("regime")
        arr[:, d0:] = np.clip(arr[:, d0:] + da, a_lo, a_hi); dep[:, d0:] = np.clip(dep[:, d0:] + dd, d_lo - 2, d_hi)
    if "rest_dow" in PV.PAR:                  # (day of week, Monday = 0; DoD) weekly rest day
        wd, x = PV.v("rest_dow"); dod[:, (np.arange(nDays) + 6) % 7 == wd] = x
    if "arr_dod_rho" in PV.PAR:               # (revision) later plug-in -> deeper discharge, within each driver
        c = PV.v("arr_dod_rho")
        for i, v in enumerate(veh):
            za = (arr[i] - v.mu_arr) / max(PV.v("arr_sd_within"), 1e-6)
            dod[i] = np.clip(np.sqrt(1 - c ** 2) * (dod[i] - v.mu_dod) + c * sw * za + v.mu_dod, m_lo, m_hi)
    dep = np.maximum(dep, arr + 3.0)          # at least 3 h connected
    z = rs.normal(0, 1, (n, nDays))            # SOC-estimate noise (standardised)
    u = rs.uniform(0, 1, (n, nDays))           # RAND strategy draws
    return dict(arr=arr, dep=dep, dod=dod, z=z, u=u)


def soc_bias(chem):
    """(revision) systematic error of the plug-in SOC estimate; zero unless a shift scenario sets it."""
    if chem == "LA" and "socEst_bias_LA" in PV.PAR:
        return PV.v("socEst_bias_LA")
    return 0.0


# ====================================================================== planning (LP)
def plan_lp(t0, veh, active, info, Bph, wt, objective):
    """LP/MPC plan from slot t0. active: list of vehicle indices still charging.
    info[k]: dict(E_rem, dep_slot, soc_hat, C_plan). Bph: (3, T) base load per phase (kW).
    wt: (T,) objective weight per slot. objective: 'VF' (total) or 'TA' (per phase).
    Returns p (n, T) planned grid power (kW)."""
    n = len(veh)
    win = {k: list(range(t0, max(t0, min(info[k]["dep_slot"], T)))) for k in active}
    win = {k: w for k, w in win.items() if len(w) > 0}
    p_out = np.zeros((n, T))
    if not win:
        return p_out
    # variable indexing
    idx = {}; c = []
    for k, w in win.items():
        for t in w:
            idx[(k, t)] = len(c); c.append(1e-6 * (t - t0))     # tie-break: earlier is safer
    iu = {}
    for k in win:
        iu[k] = len(c); c.append(float(os.environ.get("LP_M", "1e4")))                            # unserved kWh penalty: above 2 X / DT * wt (max. marginal value of the squares) for every run
    horizon = sorted({t for w in win.values() for t in w})
    groups = [1, 2, 3] if objective == "TA" else [0]
    gA = PV.v("obj_A_weight") if "obj_A_weight" in PV.PAR else 0.0
    if objective == "TA" and gA > 0 and any(veh[k].charger == "A" for k in win):
        groups = groups + [4]                 # (revision) neutral-aware: squared total power of all A chargers
    iz = {}
    for gph in groups:
        for t in horizon:
            iz[(gph, t)] = len(c); c.append(wt[t] * (gA if gph == 4 else 1.0))
    nv = len(c)
    rows, cols, vals, b = [], [], [], []
    r = 0
    # energy: -sum p dt - u <= -E_rem
    for k, w in win.items():
        for t in w:
            rows.append(r); cols.append(idx[(k, t)]); vals.append(-DT)
        rows.append(r); cols.append(iu[k]); vals.append(-1.0); b.append(-info[k]["E_rem"]); r += 1
    # taper: p_t - b_j * (eta dt / C) sum_{tau<=t} p_tau <= a_j + b_j soc_hat
    ub = np.full(nv, np.inf); lb = np.zeros(nv)
    for k, w in win.items():
        v = veh[k]; segs = v.concave_segments(info[k]["C_plan"]); g = v.eta_nom() * DT / info[k]["C_plan"]
        pmax = float(v.pgrid_max(info[k]["soc_hat"]))
        for t in w:
            ub[idx[(k, t)]] = max(pmax, 0.0)
        for a, bj in segs:
            if bj >= 0:
                continue                                       # non-binding (covered by ub)
            for j, t in enumerate(w):
                # evaluated at the end-of-slot SOC (implicit, conservative): the slot's own energy
                # counts, because the power falls while the SOC rises inside the slot
                rows.append(r); cols.append(idx[(k, t)]); vals.append(1.0 - bj * g)
                for tau in w[:j]:
                    rows.append(r); cols.append(idx[(k, tau)]); vals.append(-bj * g)
                b.append(a + bj * info[k]["soc_hat"]); r += 1
    # epigraph of squares: z >= 2 c X - c^2, X = base + sum p
    Pev = sum(float(veh[k].pgrid_max(0.0)) for k in win)
    for gph in groups:
        inA = (lambda k: veh[k].charger == "A") if gph == 4 else (lambda k: gph == 0 or veh[k].phase == gph)
        base = Bph.sum(axis=0) if gph == 0 else (np.zeros(Bph.shape[1]) if gph == 4 else Bph[gph - 1])
        xmax = base.max() + sum(float(veh[k].pgrid_max(0.0)) for k in win if inA(k))
        cs = np.linspace(0, max(xmax, 1e-3), int(PV.v("n_tangent")) if "n_tangent" in PV.PAR else 14)
        for t in horizon:
            for cj in cs:
                rows.append(r); cols.append(iz[(gph, t)]); vals.append(-1.0)
                for k in win:
                    if (k, t) in idx and inA(k):
                        rows.append(r); cols.append(idx[(k, t)]); vals.append(2 * cj)
                b.append(cj * cj - 2 * cj * base[t]); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    lb[[iz[key] for key in iz]] = -np.inf
    args = (np.array(c),)
    kw = dict(A_ub=A, b_ub=np.array(b), bounds=list(zip(lb, ub)))
    res = linprog(*args, method="highs", **kw)
    if res.status != 0:
        # rare HiGHS numerical status (e.g. "model_status Unknown, primal Feasible"): retry with the
        # dual simplex and then the interior-point solver before giving up
        for m in ("highs-ds", "highs-ipm"):
            res = linprog(*args, method=m, **kw)
            if res.status == 0:
                break
    if res.status != 0:
        # last resort: the same LP with a scaled objective (the optimum is unchanged)
        for sc in (1e-2, 1e-4):
            for m in ("highs-ds", "highs-ipm", "highs"):
                res = linprog(np.array(c) * sc, method=m, **kw)
                if res.status == 0:
                    break
            if res.status == 0:
                break
    if res.status != 0:
        raise RuntimeError("LP failed: " + res.message)
    x = res.x
    for (k, t), i in idx.items():
        p_out[k, t] = max(x[i], 0.0)
    return p_out


# ====================================================================== day simulation
def simulate_day(veh, beh, d, strategy, soc_start, Bph, theta, forecast=None, root=ROOT):
    """Simulate one window (12:00 d -> 12:00 d+1).
    soc_start: (n,) SOC at the end of the previous window (carry-over); the day's driving
    lowers it by DoD. Bph: (3, T) other customers' load per phase on the garage DT (kW, forecast).
    theta: (T,) ambient temperature. forecast: dict with arrays E_q, dep_q (hours) for the ML planner.
    Returns dict with P (n,T) average grid kW, duty (n,T), Pon (n,T), soc (n,T+1), E_need, E_del,
    unserved_kwh (n,), soc_end (n,)."""
    n = len(veh)
    arr = beh["arr"][:, d]; dep = beh["dep"][:, d]
    soc0 = np.maximum(soc_start - beh["dod"][:, d], 0.05)
    E_need = np.array([v.energy_to_full(s) for v, s in zip(veh, soc0)])
    sd_est = np.array([PV.v("socEst_sd_LA") if v.chem == "LA" else PV.v("socEst_sd_LI") for v in veh])
    bias = np.array([soc_bias(v.chem) for v in veh])
    soc_hat0 = np.clip(soc0 + bias + sd_est * beh["z"][:, d], 0.0, 0.98)
    a_slot = np.ceil((arr - T0) / DT - 1e-9).astype(int)
    d_slot = np.floor((dep - T0) / DT + 1e-9).astype(int)
    soc = soc0.copy(); E_del = np.zeros(n); full = np.zeros(n, bool)
    P = np.zeros((n, T)); duty = np.zeros((n, T)); Pon = np.zeros((n, T)); S = np.zeros((n, T + 1))
    onm = np.zeros((n, T), int)       # ON minutes per slot (charger A duty cycling)
    # rule-based start slots
    start = a_slot.copy()
    if strategy == "TIMER":
        start = a_slot + int(round(PV.v("t_timer") / DT))
    elif strategy == "TOU":
        start = np.maximum(a_slot, int(round((PV.v("t_tou") - T0) / DT)))
    elif strategy == "RAND":
        dn = int(round((PV.v("dep_naive") - T0) / DT))
        for i, v in enumerate(veh):
            Ehat = v.energy_to_full(soc_hat0[i], v.C_nom)
            tfull = int(np.ceil(Ehat / float(v.pgrid_max(0.5)) / DT))
            latest = max(a_slot[i], dn - tfull)
            start[i] = a_slot[i] + int(np.floor(beh["u"][i, d] * (latest - a_slot[i] + 1)))
    lp = strategy in ("VF", "TA", "HIST", "ML", "ORACLE")
    plan = np.zeros((n, T)); last_plan = -99; arrived_prev = np.zeros(n, bool)
    dep_plan = np.full(n, 10 ** 6)          # planned plug-out slot (release rule)
    wt = np.exp(PV.v("w_temp") * (theta - theta.mean())) if strategy in ("TA", "HIST", "ML", "ORACLE") else np.ones(T)
    for t in range(T):
        present = (t >= a_slot) & (t < d_slot)
        if lp:
            newarr = present & ~arrived_prev
            if newarr.any() or (t - last_plan) >= int(round(PV.v("replan_h") / DT)):
                info = {}
                active = [i for i in range(n) if present[i] and not full[i]]
                for i in active:
                    v = veh[i]
                    if strategy == "ORACLE":
                        E_tot, dslot, Cp, sh = E_need[i], d_slot[i], v.C, soc0[i]
                    elif strategy in ("ML", "HIST"):
                        E_tot = forecast["E_q"][i, d]; dslot = int(np.floor((forecast["dep_q"][i, d] - T0) / DT))
                        Cp = v.C_nom; sh = soc_hat0[i]
                    else:
                        E_tot = v.energy_to_full(soc_hat0[i], v.C_nom); dslot = int(round((PV.v("dep_naive") - T0) / DT))
                        Cp = v.C_nom; sh = soc_hat0[i]
                    rem = E_tot - E_del[i]
                    if rem <= 0.05:                                 # estimate used up, battery not full yet
                        rem = 0.5 * float(v.pgrid_max(0.9))         # plan a 30-min top-up, re-plan later
                    sh_now = min(sh + E_del[i] * v.eta_nom() / Cp, 0.99)
                    info[i] = dict(E_rem=rem, dep_slot=max(dslot, t + 1), soc_hat=sh_now, C_plan=Cp)
                    dep_plan[i] = dslot
                obj = "VF" if strategy == "VF" else "TA"
                plan = plan_lp(t, veh, active, info, Bph, wt, obj) if active else np.zeros((n, T))
                last_plan = t
            target = plan[:, t].copy()
            # release rule: in the last hour before the planned plug-out a vehicle that is not
            # full charges at full power (operating safeguard against planning error)
            rel = present & ~full & (t >= dep_plan - int(round(1.0 / DT)))
            target[rel] = np.inf
        else:
            target = np.where(t >= start, np.inf, 0.0)
        arrived_prev = present.copy()
        for i, v in enumerate(veh):
            S[i, t] = soc[i]
            if not present[i] or full[i] or target[i] <= 0:
                continue
            pmax0 = float(v.pgrid_max(soc[i]))
            frac = 1.0 if not np.isfinite(target[i]) else min(target[i] / max(pmax0, 1e-9), 1.0)
            on_min = int(round(frac * NSUB)) if v.charger == "A" else NSUB
            if on_min == 0:
                continue
            e_grid = 0.0; used = 0
            for m in range(on_min):
                used = m + 1
                pm = float(v.pgrid_max(soc[i]))
                pg = pm if v.charger == "A" else min(pm, target[i] if np.isfinite(target[i]) else pm)
                e = pg * DT / NSUB
                ds = e * float(v.eta_ch(soc[i])) * v.eta_bat / v.C
                if soc[i] + ds >= 1.0:
                    e *= (1.0 - soc[i]) / ds; soc[i] = 1.0; full[i] = True; e_grid += e; break
                soc[i] += ds; e_grid += e
            P[i, t] = e_grid / DT; E_del[i] += e_grid; onm[i, t] = used
            Pon[i, t] = pmax0 if v.charger == "A" else P[i, t]
            duty[i, t] = (P[i, t] / Pon[i, t]) if Pon[i, t] > 0 else 0.0
    S[:, T] = soc
    unserved = np.array([v.energy_to_full(s) if s < 0.999 else 0.0 for v, s in zip(veh, soc)])
    return dict(P=P, duty=duty, Pon=Pon, onm=onm, soc=S, E_need=E_need, E_del=E_del, unserved_kwh=unserved,
                soc_end=soc.copy(), soc0=soc0, soc_hat0=soc_hat0, arr=arr, dep=dep)


def export_vehicles(veh, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["k", "V", "chem", "charger", "Ah", "SOH", "C_kWh", "Pdc_kW", "eta_bat", "phase", "mu_arr_h", "mu_dep_h", "mu_dod"])
        for v in veh:
            w.writerow([v.k, v.V, v.chem, v.charger, round(v.Ah, 2), round(v.SOH, 3), round(v.C, 3), round(v.Pdc, 3),
                        v.eta_bat, v.phase, round(v.mu_arr, 3), round(v.mu_dep, 3), round(v.mu_dod, 3)])


def export_for_simulink(root=ROOT):
    """Vehicle lists for the Simscape garage model (code/simulink/run_pq_v2.m). Lead-acid EMF at the
    charger design point (Ecell_design per cell); DC power in W; charger type A/B."""
    cases = {"MIX_N10": make_garage(0), "A_N10": make_garage(0, n_li=0, charger="A"),
             "B_N10": make_garage(0, n_li=0, charger="B")}
    for n in (5, 15, 20):
        cases[f"A_N{n}"] = make_garage(0, n=n, n_li=0, charger="A")
        cases[f"B_N{n}"] = make_garage(0, n=n, n_li=0, charger="B")
    out = os.path.join(root, "results", "v2", "simulink"); os.makedirs(out, exist_ok=True)
    for name, veh in cases.items():
        with open(os.path.join(out, f"veh_{name}.csv"), "w", newline="") as f:
            w = csv.writer(f); w.writerow(["phase", "V", "E", "Pdc", "type"])
            for v in veh:
                w.writerow([v.phase, v.V, v.V / 2 * PV.v("Ecell_design"), round(v.Pdc * 1000, 1), v.charger])
    return list(cases)


if __name__ == "__main__":
    import time
    veh = make_garage(0)
    os.makedirs(os.path.join(ROOT, "results", "v2"), exist_ok=True)
    export_vehicles(veh, os.path.join(ROOT, "results", "v2", "garage_vehicles.csv"))
    for v in veh:
        print(v.k, v.V, v.chem, v.charger, round(v.Ah), round(v.SOH, 2), round(v.C, 2), round(v.Pdc, 2), v.phase,
              round(v.mu_arr, 2), round(v.mu_dep, 2), round(v.mu_dod, 2), "Pg0=%.2f" % v.pgrid_max(0.2), "E0.2->1=%.2f" % v.energy_to_full(0.2))
    beh = behaviour(veh, 3)
    Bph = np.full((3, T), 10.0); th = 28 + 3 * np.sin(np.arange(T) / T * 2 * np.pi)
    for s in STRATS:
        t0 = time.time()
        fc = None
        if s == "ML":
            fc = dict(E_q=np.array([[v.energy_to_full(0.2)] * 3 for v in veh]), dep_q=np.full((10, 3), 30.5))
        r = simulate_day(veh, beh, 0, s, np.ones(10), Bph, th, fc)
        print(s, "%.2fs" % (time.time() - t0), "peak %.2f kW" % r["P"].sum(0).max(), "E %.1f/%.1f" % (r["E_del"].sum(), r["E_need"].sum()),
              "unserved %.2f" % r["unserved_kwh"].sum())
