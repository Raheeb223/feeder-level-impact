"""Calibrate the feeder load to the published FY2022-23 import energy and report the base case.

Load shape: the 2023 PGCB hourly national demand normalised to its annual mean (data/base_profile_2023.csv).
Scale: the mean feeder load P_mean (kW) is chosen so that the simulated annual import (load +
technical losses) equals DPDC's published import of the feeder (14,217,607 kWh). Non-technical loss
is physically consumed energy, so it is part of the load.
Outputs: results/v2/feeder_calibration.json and results/v2/feeder_base_hourly.csv
"""
import json, os, sys
import numpy as np
import params_v2 as PV
from feeder_dss import Feeder, ROOT


def base_shape(root=ROOT):
    D = np.loadtxt(os.path.join(root, "data", "base_profile_2023.csv"), delimiter=",")   # 365 x 24, MW
    return D / D.mean()


def annual(F, Dn, Pmean):
    F.set_base(Pmean)
    z = np.zeros(F.n_ev)
    rec = {k: [] for k in ["Phead_kw", "Ploss_kw", "Qhead_kvar", "Vmv_min", "Sdt_kva", "Vgar_min", "Idt_n"]}
    for d in range(Dn.shape[0]):
        for h in range(24):
            o = F.solve_step(Dn[d, h], z, np.ones(F.n_ev))
            for k in rec:
                rec[k].append(o["Vgar_pn"].min() / 230.0 if k == "Vgar_min" else o[k])
    return {k: np.array(v) for k, v in rec.items()}


def calibrate(F, Dn, E_target):
    P = E_target / 8760 * 0.97
    for it in range(6):
        r = annual(F, Dn, P)
        E = r["Phead_kw"].sum()
        P *= E_target / E
        if abs(E / E_target - 1) < 1e-4:
            break
    return P, annual(F, Dn, P)


def main(root=ROOT, **ov):
    F = Feeder(root, **ov)
    Dn = base_shape(root)
    E_t = PV.v("E_import_FY23")
    P, r = calibrate(F, Dn, E_t)
    Ppk = r["Phead_kw"].max()
    gdt_kva = F.kva_g
    res = dict(P_mean_load_kw=P, E_import_sim_kwh=float(r["Phead_kw"].sum()), E_target_kwh=E_t,
               tech_loss_pct=float(r["Ploss_kw"].sum() / r["Phead_kw"].sum() * 100),
               total_loss_pub_pct=(1 - PV.v("E_sold_FY23") / E_t) * 100,
               P_head_peak_kw=float(Ppk), Q_head_at_peak_kvar=float(r["Qhead_kvar"][r["Phead_kw"].argmax()]),
               load_factor=float(r["Phead_kw"].mean() / Ppk), Vmv_min_year=float(r["Vmv_min"].min()),
               Vgar_min_year_pu230=float(r["Vgar_min"].min()), garage_dt_peak_util=float(r["Sdt_kva"].max() / gdt_kva),
               dt_peak_util_feeder=float(Dn.max() * P / (sum(float(d["kVA"]) for d in F.dts) * PV.v("pf_load"))),
               peak_current_A=float(np.hypot(Ppk, r["Qhead_kvar"][r["Phead_kw"].argmax()]) / (np.sqrt(3) * 11.0)),
               garage_dt=F.dts[F.ig]["name"], garage_dist_m=F.garage_dist_m, Ssc11_MVA=F.Ssc11_MVA,
               route_km=sum(float(l["length_m"]) for l in F.lines) / 1e3, Idt_n_max=float(r["Idt_n"].max()))
    out = os.path.join(root, "results", "v2"); os.makedirs(out, exist_ok=True)
    json.dump(res, open(os.path.join(out, "feeder_calibration.json"), "w"), indent=1)
    np.savetxt(os.path.join(out, "feeder_base_hourly.csv"),
               np.c_[r["Phead_kw"], r["Qhead_kvar"], r["Ploss_kw"], r["Vmv_min"], r["Sdt_kva"], r["Vgar_min"]],
               delimiter=",", header="Phead_kw,Qhead_kvar,Ploss_kw,Vmv_min_pu,Sgdt_kva,Vgar_min_pu230", comments="", fmt="%.5f")
    PV.write_table(root)
    print(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    main()
