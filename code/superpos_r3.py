"""Revision 3: superposition (Eq. 8, single-charger sweeps) against the full Simscape garage of ten diode-bridge
chargers at seven operating points (simulink/run_superpos_r3.m -> results/v2/r3_superpos_cluster.csv).
For every case the superposition uses what the annual study uses: the sweep spectrum and grid power of each
charger at the cell EMF of the case, on the network at its night-time voltage and without background distortion.
Writes results/v2/r3_superpos_summary.csv."""
import os
import numpy as np
import pandas as pd
import garage_model as G
from harmonics_v2 import Spectra, day_harmonics

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

if __name__ == "__main__":
    C = pd.read_csv(os.path.join(ROOT, "results", "v2", "r3_superpos_cluster.csv"))
    SP = Spectra(ROOT)
    veh = G.make_garage(0, n_li=0, charger="A")
    out = []
    for case, d in C.groupby("case", sort=False):
        E = float(d.Ecell.iloc[0])
        n = len(veh)
        soc = float(np.interp(E, G.PV.v("taper_e"), G.PV.v("taper_soc")))
        sim = dict(P=np.zeros((n, 1)), Pon=np.zeros((n, 1)), onm=np.full((n, 1), 15), soc=np.full((n, 2), soc))
        for i, v in enumerate(veh):
            pg = float(np.interp(E, *zip(*sorted((e, SP.Pg[(60 if v.V >= 54 else 48, e)]) for (V, e) in SP.Pg if V == (60 if v.V >= 54 else 48)))))
            pg *= v.Pdc / 0.9          # charger scaled to its rating, as in Eq. (4)
            sim["P"][i, 0] = pg; sim["Pon"][i, 0] = pg
        Iph, In, _ = day_harmonics(SP, veh, sim)
        d = d.sort_values("h")
        ph = d[["ph1", "ph2", "ph3"]].values / np.sqrt(2)          # Simscape peak -> rms
        inn = d["In"].values / np.sqrt(2)
        sup = Iph[0].T; supn = In[0]
        num = lambda X: np.sqrt((X[1:] ** 2).sum(axis=0))
        out.append(dict(case=case, Ecell=E, Vrel=float(d.Vrel.iloc[0]), bg=float(d.bg.iloc[0]),
                        P_sim_kW=float(d.Pgarage_kW.iloc[0]), P_sup_kW=float(sim["P"].sum()), THDv_sim=float(d.THDv.iloc[0]),
                        I1_err_pct=100 * (sup[0].sum() / ph[0].sum() - 1),
                        Ih_err_pct=100 * (num(sup).sum() / num(ph).sum() - 1),
                        I3_err_pct=100 * (sup[2].sum() / ph[2].sum() - 1),
                        In3_err_pct=100 * (supn[2] / inn[2] - 1),
                        THDi_sim=100 * float(np.mean(num(ph) / ph[0])), THDi_sup=100 * float(np.mean(num(sup) / sup[0]))))
    S = pd.DataFrame(out)
    S.to_csv(os.path.join(ROOT, "results", "v2", "r3_superpos_summary.csv"), index=False)
    print(S.round(2).to_string())
