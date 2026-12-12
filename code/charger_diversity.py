"""Phase-angle diversity between diode-bridge chargers (revision, reviewer comment on coherent triplens).

The 300 Latin-hypercube designs of charger_uncertainty.py (same seed, same ranges) are solved again with the
independent Python circuit (verify_chargerA.py), now keeping the complex current spectrum (magnitude and angle of
h = 1..50 relative to the supply voltage). Every design is evaluated at the design EMF (2.15 V/cell) of its own
pack voltage, so that only the design differs; the operating-point dependence is kept from the reference sweep.

Output: results/v2/charger_diversity.npz with
  r  (300, 50) complex  modifier  [X_j(h)/|X_j(1)|] / [X_0(h)/|X_0(1)|],  r(1) = 1
  V  (300,)             pack voltage of the design
  th3, th5 (300,)       angle of h3 and h5 relative to the fundamental (deg), for reporting
and results/v2/charger_diversity.csv (one row per design: |r3|, angle of r3, ...)."""
import csv, os
import numpy as np
from multiprocessing import Pool
from scipy.stats import qmc
import verify_chargerA as C

ROOT = C.ROOT
N = 300
E_DESIGN = 2.15


def one(a):
    k, x = a
    C.Xpu, C.Rpu = x[0], x[1]
    C.Ldc, C.Rint, C.Vf, C.Ron = x[2], x[3], x[4], x[5]
    V = 60 if x[7] > 0.5 else 48
    P = x[6]; d0 = C.design
    C.design = lambda E, _P: d0(E, P) * (230.0 / x[9])
    try:
        X = C.run(V, E_DESIGN, spec=True)
    finally:
        C.design = d0
    return k, V, X


def base(V):
    return C.run(V, E_DESIGN, spec=True)


if __name__ == "__main__":
    lo = [0.01, 0.01, 0.0001, 0.02, 0.6, 0.005, 700, 0, 2.00, 220]; hi = [0.08, 0.05, 0.005, 0.15, 1.1, 0.05, 1000, 1, 2.40, 240]
    X = qmc.scale(qmc.LatinHypercube(10, seed=2).random(N), lo, hi)
    with Pool(int(os.environ.get("NPROC", 12))) as p:
        X0 = dict(zip((48, 60), p.map(base, (48, 60))))
        R = p.map(one, list(enumerate(X)), chunksize=4)
    R.sort()
    r = np.zeros((N, 50), complex); Vs = np.zeros(N, int); rows = []
    for k, V, Xj in R:
        x0 = X0[V]
        nj = Xj[1:51] / abs(Xj[1]); n0 = x0[1:51] / abs(x0[1])
        rr = nj / n0; rr[0] = 1.0
        r[k] = rr; Vs[k] = V
        a = lambda h: np.degrees(np.angle(Xj[h]) - h * np.angle(Xj[1]))
        rows.append(dict(i=k, V=V, I3_pct=100 * abs(Xj[3]) / abs(Xj[1]), I5_pct=100 * abs(Xj[5]) / abs(Xj[1]),
                         THD_pct=100 * np.sqrt((abs(Xj[2:51]) ** 2).sum()) / abs(Xj[1]),
                         r3_mag=abs(rr[2]), r3_deg=np.degrees(np.angle(rr[2])), r5_mag=abs(rr[4]), r5_deg=np.degrees(np.angle(rr[4])),
                         th3_rel_deg=(a(3) + 180) % 360 - 180, th5_rel_deg=(a(5) + 180) % 360 - 180))
    th3 = np.array([q["th3_rel_deg"] for q in rows]); th5 = np.array([q["th5_rel_deg"] for q in rows])
    np.savez(os.path.join(ROOT, "results", "v2", "charger_diversity.npz"), r=r, V=Vs, th3=th3, th5=th5)
    with open(os.path.join(ROOT, "results", "v2", "charger_diversity.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
    d3 = np.array([q["r3_deg"] for q in rows]); m3 = np.array([q["r3_mag"] for q in rows])
    print("r3 angle deg: p5/p50/p95", np.percentile(d3, [5, 50, 95]).round(1), " |r3| p5/p50/p95", np.percentile(m3, [5, 50, 95]).round(2))
    # coherence of the h3 phasors of the designs (1 = identical angles); mean resultant length
    for h in (3, 5, 9):
        u = r[:, h - 1] / np.abs(r[:, h - 1])
        print("h%d mean resultant length of design angles: %.3f" % (h, abs(u.mean())))
