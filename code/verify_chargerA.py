"""Independent check of the Simscape charger A (line-frequency transformer, diode bridge, DC inductor, battery EMF).
The circuit equations are integrated in Python without Simscape (backward Euler, 2 us):
  source -> (Rs, Ls) -> terminal v1 -> core branch (Rm || Lm, 0.5 of the leakage on either side) -> bridge -> Ldc, Rint, EMF
and compared with the EMF sweep of run_pq_v2.m. Output: results/v2/chargerA_verification.csv"""
import csv, json, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
J = json.load(open(os.path.join(ROOT, "results", "v2", "garage_pcc.json")))
w = 2 * np.pi * 50
Sb, Rpu, Xpu, Rm_pu, Lm_pu, Rint, Ldc, Vf, Ron = 1500.0, 0.03, 0.03, 40.0, 200.0, 0.06, 1e-3, 0.8, 0.01


def design(E, P):
    """secondary voltage for P (EMF power) at 230 V, as design_chargerA.m"""
    def p(V2):
        Zb = V2 ** 2 / Sb; R = 2 * Rpu * Zb + Rint + 2 * Ron; L = 2 * Xpu * Zb / w + Ldc
        dt = 2e-6; n = int(0.2 / dt); vv = np.abs(np.sqrt(2) * V2 * np.sin(w * dt * np.arange(1, n + 1))) - 2 * Vf - E
        i = 0.0; acc = 0.0
        for k in range(n):
            i = max(0.0, i + dt * (vv[k] - R * i) / L)
            if k >= n - 10000: acc += i
        return E * acc / 10000
    a, b = E / np.sqrt(2) * 1.02, E * 1.5
    for _ in range(30):
        m = (a + b) / 2
        if p(m) > P: b = m
        else: a = m
    return (a + b) / 2


def run(V, e, dt=2e-6, T=0.3, spec=False):
    E = V / 2 * e; V2 = design(V / 2 * 2.15, 900.0); Zb1 = 230 ** 2 / Sb
    # network seen by one phase-neutral charger, 415 V side: source + DT (Dyn: single-phase load, zero sequence sees
    # the DT only -> 2/3 of the 11 kV part) + phase and neutral conductor
    Zs = (415 ** 2 / (J["Ssc_hv_MVA"] * 1e6)) / np.hypot(1, J["XR_hv"]) * (1 + 1j * J["XR_hv"]) * 2 / 3
    Zt = (J["dt_Rpct"] + 1j * J["dt_Xpct"]) / 100 * 415 ** 2 / (J["dt_kVA"] * 1e3)
    Zc = 2 * (J["lv_branch_R_ohm"] + 1j * w * J["lv_branch_L_H"])
    Z = Zs + Zt + Zc
    # open-circuit LV voltage: base load drop (balanced)
    Zs1 = Zs * 1.5 + Zt; V0 = 415 / np.sqrt(3) * J["Vhv_night_pu"]
    P0 = J["Pbase_night_kW"] * 1e3 / 3; Yl = (P0 - 1j * P0 * np.tan(np.arccos(0.9))) / (415 / np.sqrt(3)) ** 2
    Vlv = abs(V0 / (1 + Zs1 * Yl)); Z = Z  # base-load admittance is small against 1/Z
    # states: source current is (primary), referred to 230 V side; a = turns ratio
    a = 230 / V2
    R1, L1 = Z.real + Rpu * Zb1, Z.imag / w + Xpu * Zb1 / w
    Rm, Lm = Rm_pu * Zb1, Lm_pu * Zb1 / w
    R2 = (Rpu * Zb1) + a * a * (Rint + 2 * Ron); L2 = Xpu * Zb1 / w + a * a * Ldc; Eb = a * (E + 2 * Vf)
    n = int(T / dt); i1 = np.zeros(n); i2 = np.zeros(n); x1 = im = x2 = 0.0
    vs = np.sqrt(2) * Vlv * np.sin(w * dt * np.arange(n))
    L2a = Xpu * Zb1 / w
    for k in range(n):
        # core node voltage: KCL i1 = u/Rm + im + i2
        # (implicit in u, so that the step is stable for any leakage)
        b1 = x1 + dt * (vs[k] - R1 * x1) / L1
        u = Rm * (b1 - im - x2) / (1 + Rm * dt * (1 / L1 + 1 / Lm))                       # rectifier blocked
        s = 1 if (x2 > 0 or (x2 == 0 and u > Eb)) else (-1 if (x2 < 0 or (x2 == 0 and u < -Eb)) else 0)
        if s:
            u = Rm * (b1 - im - x2 + dt * (s * Eb + R2 * x2) / L2) / (1 + Rm * dt * (1 / L1 + 1 / Lm + 1 / L2))
        x1 = b1 - dt * u / L1
        im += dt * u / Lm
        # rectifier: continuous sign conduction, i2 cannot change sign within one interval
        if s > 0:
            x2 = max(0.0, x2 + dt * (u - Eb - R2 * x2) / L2)
        elif s < 0:
            x2 = min(0.0, x2 + dt * (u + Eb - R2 * x2) / L2)
        i1[k], i2[k] = x1, x2
    m = int(0.1 / dt); i = i1[-m:]; v = vs[-m:] - 0
    X = 2 * np.fft.fft(i)[:51 * 5 + 1:5][:51] / m
    thd = np.sqrt((abs(X[2:]) ** 2).sum()) / abs(X[1]); idc = a * np.abs(i2[-m:])
    vg = v - Z.real * i; dv = (Z.imag / w) * np.gradient(i, dt); P1 = np.mean((v - (Zt + Zs).real * i) * i)
    if spec:
        return X[:51]
    return dict(Pgrid=P1, Pbat=E * idc.mean() + Rint * (idc ** 2).mean(), THD=100 * thd, I3=100 * abs(X[3]) / abs(X[1]), I5=100 * abs(X[5]) / abs(X[1]), V2=V2)


if __name__ == "__main__":
    from itertools import product
    sw = {(int(float(r["V"])), round(float(r["Ecell_V"]), 2)): r for r in csv.DictReader(open(os.path.join(ROOT, "results", "v2", "pq_v2_taper_both.csv")))}
    spc = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "results", "v2", "pq_v2_sweep_spectra.csv"))):
        if r["type"] == "A": spc[(int(float(r["V"])), round(float(r["Ecell_or_frac"]), 2), int(r["h"]))] = float(r["Irms_A"])
    out = []
    for V, e in product((60, 48), (2.0, 2.15, 2.3, 2.45)):
        m = run(V, e); s = sw[(V, e)]
        for q, a, b in (("Pgrid_W", m["Pgrid"], float(s["Pgrid_W"])), ("Pbattery_W", m["Pbat"], float(s["Pbattery_W"])), ("THDi_pct", m["THD"], float(s["THDi_pct"])),
                        ("I3_pct", m["I3"], 100 * spc[(V, e, 3)] / spc[(V, e, 1)]), ("I5_pct", m["I5"], 100 * spc[(V, e, 5)] / spc[(V, e, 1)])):
            out.append(dict(V=V, Ecell=e, quantity=q, python=a, simscape=b, diff_pct=100 * (a - b) / b)); print(V, e, q, round(a, 2), round(b, 2), f"{100 * (a - b) / b:+.2f} %", flush=True)
    with open(os.path.join(ROOT, "results", "v2", "chargerA_verification.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, list(out[0])); wr.writeheader(); wr.writerows(out)
