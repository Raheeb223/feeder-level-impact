"""Compare field measurements with the model (see docs/MEASUREMENT_PROTOCOL.md).

Reads data/measured/*.csv if present; does nothing otherwise. The road test
(data/field_test_normal.csv) is analysed by field_test_v2.py. Output: results/v2/measured_comparison.json and a printed summary.
  garage_log.csv        vehicle,date,plug_in,plug_out,kWh,full,V,Ah      (times as YYYY-MM-DD HH:MM)
  charger_harmonics.csv  charger,type,h,I_A                                (type A or B; h = 1 is the fundamental)
  charger_session.csv    charger,type,time_min,Vac_V,Iac_A,Pac_W,PF,THDi_pct,battery_V,battery_A
"""
import csv, json, os
import numpy as np
import pandas as pd
import params_v2 as PV

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "data", "measured")


def desc(x):
    x = np.asarray(x, float)
    return dict(n=int(len(x)), mean=float(x.mean()), sd=float(x.std(ddof=1)), p05=float(np.percentile(x, 5)), p95=float(np.percentile(x, 95)))


def garage_log(p):
    d = pd.read_csv(p, parse_dates=["plug_in", "plug_out"]).sort_values(["vehicle", "plug_in"])
    night = (d.plug_in - pd.Timedelta(hours=12)).dt.normalize()         # window starts at 12:00
    arr = (d.plug_in - night) / pd.Timedelta(hours=1); dep = (d.plug_out - night) / pd.Timedelta(hours=1)
    g = d.assign(night=night, dep=dep).groupby("vehicle")
    # only nights with seven earlier nights of the same vehicle, all ended full, can be forecast without bias
    m7 = g.kWh.transform(lambda s: s.shift(1).rolling(7).mean()); d7 = g.dep.transform(lambda s: s.shift(1).rolling(7).mean())
    ok = m7.notna() & (d.full == 1)
    out = dict(plug_in_h=desc(arr), plug_out_h=desc(dep), kWh=desc(d.kWh), share_full=float(d.full.mean()),
               within_vehicle_sd=dict(plug_in=float(arr.groupby(d.vehicle).std().mean()), plug_out=float(dep.groupby(d.vehicle).std().mean()),
                                      kWh=float(g.kWh.std().mean())),
               assumed=dict(arr_pop=PV.v("arr_pop"), dep_pop=PV.v("dep_pop"), arr_sd_within=PV.v("arr_sd_within"), dep_sd_within=PV.v("dep_sd_within")),
               kWh_per_nameplate=desc(d.kWh / (d.V * d.Ah / 1000)))
    if ok.any():
        out["mean7_MAE_kWh"] = float((m7[ok] - d.kWh[ok]).abs().mean()); out["mean7_MAE_plug_out_h"] = float((d7[ok] - dep[ok]).abs().mean())
        out["n_forecast_nights"] = int(ok.sum())
    return out


def harmonics(p):
    from harmonics_v2 import Spectra
    SP = Spectra(ROOT); out = {}
    for (c, t), x in pd.read_csv(p).groupby(["charger", "type"]):
        x = x.set_index("h").I_A
        r = dict(THDi_pct=float(100 * np.sqrt((x[x.index >= 2] ** 2).sum()) / x[1]), I3_pct=float(100 * x.get(3, np.nan) / x[1]))
        S = np.abs(SP.unit("A", 60.0, PV.v("Ecell_design"), 1.0) if t == "A" else SP.unit("B", 60.0, 1.0, 1.0))
        # spectra are compared over the measured harmonics only
        k = [int(h) for h in x.index if 2 <= h <= len(S)]
        r["model_THDi_pct"] = float(100 * np.sqrt(sum(S[h - 1] ** 2 for h in k)) / S[0]); r["model_I3_pct"] = float(100 * S[2] / S[0])
        out[f"{c} ({t})"] = r
    return out


def session(p):
    out = {}
    for (c, t), x in pd.read_csv(p).groupby(["charger", "type"]):
        e = (x.battery_V * x.battery_A / x.Pac_W)[x.Pac_W > 0]
        out[f"{c} ({t})"] = dict(efficiency=desc(e), PF=desc(x.PF), THDi_pct=desc(x.THDi_pct), Pac_max_W=float(x.Pac_W.max()))
    return out


if __name__ == "__main__":
    res = {}
    for name, f in (("garage_log", garage_log), ("charger_harmonics", harmonics), ("charger_session", session)):
        p = os.path.join(D, name + ".csv")
        if os.path.exists(p):
            res[name] = f(p)
    if not res:
        print("no measured data in data/measured/ (see docs/MEASUREMENT_PROTOCOL.md)")
    else:
        json.dump(res, open(os.path.join(ROOT, "results", "v2", "measured_comparison.json"), "w"), indent=1)
        print(json.dumps(res, indent=1))
