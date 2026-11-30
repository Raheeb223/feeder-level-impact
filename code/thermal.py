"""IEEE C57.91-2011 Clause 7 top-oil / hot-spot model with IEEE C57.110 harmonic loss factors.
Python port of transformer_thermal.m and harmonic_loss_factor.m (v1). Equality is checked by
code/verify_thermal_port.m."""
import numpy as np
import params_v2 as PV


def dt_params(R_loss=None):
    """Garage-DT thermal parameters (nameplate/GIS where available, see params_v2)."""
    return dict(dTO_R=PV.v("dt_dTO_R"), dH_R=PV.v("dt_dH_R"), R=R_loss if R_loss else 2860.0 / 480.0,
                n=PV.v("dt_n"), m=PV.v("dt_m"), tauTO_h=PV.v("dt_tauTO_h"), tauW_h=PV.v("dt_tauW_h"),
                PEC_R=PV.v("dt_PEC_R"), POSL_R=PV.v("dt_POSL_R"), ref_C=PV.v("dt_life_ref_C"),
                life_h=PV.v("dt_life_h"))


def harmonic_loss_factor(Ih_over_I1, h):
    """Ih_over_I1: (H, M) with row 0 = 1. Returns F_HL, F_HL-STR (M,)."""
    r2 = Ih_over_I1 ** 2
    den = r2.sum(axis=0)
    h = np.asarray(h, float)[:, None]
    return (r2 * h ** 2).sum(axis=0) / den, (r2 * h ** 0.8).sum(axis=0) / den


def thermal(ellTO, ellH, Tamb, dt_h, tr, nCycles=3):
    """ellTO, ellH: (nb, T) normalised losses; Tamb: (T,). Periodic steady state: the daily profile is
    repeated nCycles times and the last cycle returned. Returns thH, FEQA (per row), thTO."""
    ellTO = np.atleast_2d(ellTO); ellH = np.atleast_2d(ellH)
    nb, T = ellTO.shape
    dTOU = tr["dTO_R"] * ((ellTO * tr["R"] + 1) / (tr["R"] + 1)) ** tr["n"]
    dHU = tr["dH_R"] * np.maximum(ellH, 0) ** tr["m"]
    aTO = np.exp(-dt_h / tr["tauTO_h"]); aW = np.exp(-dt_h / tr["tauW_h"])
    dTO = dTOU[:, 0].copy(); dH = dHU[:, 0].copy()
    thH = np.zeros((nb, T)); thTO = np.zeros((nb, T))
    for c in range(nCycles):
        for k in range(T):
            dTO = dTOU[:, k] + (dTO - dTOU[:, k]) * aTO
            dH = dHU[:, k] + (dH - dHU[:, k]) * aW
            if c == nCycles - 1:
                thTO[:, k] = Tamb[k] + dTO
                thH[:, k] = thTO[:, k] + dH
    ref = tr.get("ref_C", 110.0)
    FAA = np.exp(15000.0 / (ref + 273) - 15000.0 / (thH + 273))
    return thH, FAA.mean(axis=1), thTO
