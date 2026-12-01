"""Inputs of the two network-generalisation studies.

ensemble  : 40 electrically plausible versions of the Jalkuri feeder (random spanning trees on the Delaunay graph
            of the GIS poles, conductor, temperature, spacing, source, set point, load allocation, phase shares,
            power factor, LV length). Latin hypercube over the ranges below (assumptions). Each member is
            recalibrated to the published import. -> data/ensemble/
feeders   : other DPDC feeders whose FY2022-23 import is published (Executive Summary Oct 2023, Table 34) as a
            single row whose name and substation match one GIS feeder, and which meet selection criteria (1)-(4).
            The substation is taken where the poles of the feeders with the same three-digit code converge.
            -> data/feeders/
convergence check: the same rule is compared with the OpenStreetMap substation positions.
Usage: python generalise_v2.py
"""
import collections, json, math, os
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import qmc
import feeder_reconstruct as R
import feeder_calibrate as FC
from feeder_dss import Feeder, ROOT

NENS = 40
# feeder id: (FY2022-23 import kWh, name in Table 34, substation in Table 34)
PUBLISHED = {
    "40315": (11064661, "Bhui Garh Bazar O/H", "Matuail 33/11"),
    "40308": (9546167, "Matuail Medical O/H", "Matuail 33/11"),
    "41207": (20053665, "Kutubkhali O/H", "Kazla 132/33/11"),
    "41212": (10846891, "Mukti Sarani O/H", "Kazla 132/33/11"),
    "41205": (6498618, "Paterbag O/H", "Kazla 132/33/11"),
    "41215": (12518169, "Dhania O/H", "Kazla 132/33/11"),
    "41411": (6979547, "K Ali Sarder Road O/H", "Postagola 33/11"),
    "41402": (7482680, "SOMON & SONS", "Postagola 33/11"),
    "40908": (8319175, "Kashipur", "Shitalaykha 132/33/11"),
    "40901": (14548219, "11KV Bholail", "Shitalaykha 132/33/11"),
    "40904": (5013271, "GOPCHAR", "Shitalaykha 132/33/11"),
    "40906": (5322765, "Geddar Bazar 11KV", "Shitalaykha 132/33/11"),
    "40903": (10008745, "Baburail 11KV", "Shitalaykha 132/33/11"),
    "40401": (12280065, "DCM", "Siddhirgonj 132/33"),
}
OSM_CHECK = {"403": 148114253, "407": 1422101066, "409": 1042509091}   # OSM ways of Matuail, Fatullah, Shitalakkha


def convergence(po, pre):
    """Point where the pole routes of the feeders with code prefix `pre` come together (a pole position)."""
    by = collections.defaultdict(list)
    for p in po:
        if p["FeederID"] and p["FeederID"][:3] == pre and p["LocationCodeX"] and p["LocationCodeY"]:
            by[p["FeederID"]].append((p["LocationCodeX"], p["LocationCodeY"]))
    F = [np.array(v) for v in by.values() if len(v) >= 20]
    lon0 = np.mean([f[:, 0].mean() for f in F]); lat0 = np.mean([f[:, 1].mean() for f in F])
    X = [np.column_stack(R.project(f[:, 0], f[:, 1], lon0, lat0)) for f in F]
    C = np.vstack(X)
    s = np.median([cKDTree(x).query(C)[0] for x in X], axis=0)
    i = int(s.argmin())
    lon = lon0 + math.degrees(C[i, 0] / R.R_EARTH / math.cos(math.radians(lat0))); lat = lat0 + math.degrees(C[i, 1] / R.R_EARTH)
    return (lon, lat), float(s[i]), len(F)


def write_feeder(d, buses, lines, dtrows):
    os.makedirs(d, exist_ok=True)
    R.write_csv(os.path.join(d, "buses.csv"), ["bus", "x_m", "y_m", "type"], buses)
    R.write_csv(os.path.join(d, "lines.csv"), ["from", "to", "length_m", "spans"], lines)
    k = list(dtrows[0])
    R.write_csv(os.path.join(d, "dts.csv"), k, [[str(x[c]).replace(",", ";") for c in k] for x in dtrows])


def calibrate(target, **kw):
    """Mean load (kW) for which the simulated annual import equals `target` (secant, two to four annual runs)."""
    Dn = FC.base_shape()
    F = Feeder(**kw)
    P = target / 8760 * 0.97
    for _ in range(4):
        r = FC.annual(F, Dn, P)
        E = r["Phead_kw"].sum()
        if abs(E / target - 1) < 1e-5:
            break
        P *= (target / E) ** 1.0
    return P, dict(import_kwh=float(E), tech_loss_pct=float(100 * r["Ploss_kw"].sum() / E), Vmv_min=float(r["Vmv_min"].min()),
                   peak_kw=float(r["Phead_kw"].max()), garage_dt=F.dts[F.ig]["name"], garage_dist_m=float(F.garage_dist_m))


def shares(rs, w):
    u = rs.uniform(-w, w, 3)
    return [float(x) for x in 1 / 3 + u - u.mean()]


def ensemble_member(a):
    i, u = a
    import params_v2 as PV
    dt, po, cl, osm = R.load(ROOT)
    rs = np.random.default_rng([2026, i])
    lin = lambda k, lo, hi: float(lo + (hi - lo) * u[k])
    b, l, t, summ = R.reconstruct("40312", dt, po, osm, wsigma=lin(0, 0.0, 0.6), rng=rs)
    d = f"data/ensemble/m{i:02d}"; write_feeder(os.path.join(ROOT, d), b, l, t)
    s = lin(5, 0.5, 1.0)
    w = lin(11, 0.0, 0.10)
    kw = dict(feeder_dir=d, garage_dt_name="444156", route_factor=lin(1, 0.80, 1.25), mv_conductor="dog" if u[2] < 0.5 else "wolf",
              T_cond=lin(3, 30, 75), Z_sub_pct=lin(4, 8, 12), mv_spacing_m=[0.0, s, 2 * s], Ssc33_MVA=float(500 * 4 ** u[6]),
              XR_sub=lin(7, 10, 30), Vsub_pu=lin(8, 1.0, 1.05), pf_load=lin(9, 0.85, 0.95), lv_len_m=lin(10, 50, 300),
              lv_unbalance=shares(rs, w), dt_unb={x["name"]: shares(rs, w) for x in t},
              alloc_mult={x["name"]: float(np.exp(rs.normal(0, lin(12, 0.0, 0.8)))) for x in t})
    P, info = calibrate(PV.v("E_import_FY23"), **kw)
    info.update(route_km=summ["route_length_km"])
    return dict(kw, P_mean=P), info


def feeder_case(a):
    fid, (E, _, _) = a
    dt, po, cl, osm = R.load(ROOT)
    (root, s, nf) = convergence(po, fid[:3])
    b, l, t, summ = R.reconstruct(fid, dt, po, osm, root_lonlat=root)
    c = cl.get(fid, {}); cab = (c.get("SUM_Cable11Kv") or 0) + (c.get("SUM_HTS11kv") or 0)
    info = dict(name=summ["name"], nDT=summ["nDT"], kVA=summ["kVA"], route_km=summ["route_length_km"], E_import=E,
                cable_share=cab / (summ["route_length_km"] * 1e3), conv_median_m=s, conv_feeders=nf, n200=sum(float(x["kVA"]) == 200 for x in t))
    info["used"] = bool(info["cable_share"] < 0.10 and info["n200"] > 0)
    if not info["used"]:
        return fid, None, info
    d = f"data/feeders/{fid}"; write_feeder(os.path.join(ROOT, d), b, l, t)
    kw = dict(feeder_dir=d)
    P, ci = calibrate(E, **kw); info.update(ci)
    info["mean_util"] = P / 0.9 / summ["kVA"]
    return fid, dict(kw, P_mean=P), info


if __name__ == "__main__":
    from multiprocessing import Pool
    dt, po, cl, osm = R.load(ROOT)
    chk = {}
    for pre, way in OSM_CHECK.items():
        (lon, lat), s, nf = convergence(po, pre)
        e = [x for x in osm["elements"] if x["id"] == way][0]; c = e.get("center", e)
        x, y = R.project(lon, lat, c["lon"], c["lat"])
        chk[pre] = dict(osm_way=way, dist_to_osm_m=float(np.hypot(x, y)), median_pole_dist_m=s, n_feeders=nf)
    print(json.dumps(chk, indent=1))
    U = qmc.LatinHypercube(d=13, seed=2026).random(NENS)
    for s in ("ensemble", "feeders"):
        os.makedirs(os.path.join(ROOT, "data", s), exist_ok=True)
    with Pool(10) as P:
        E = P.map(ensemble_member, list(enumerate(U)), chunksize=1)
        F = P.map(feeder_case, list(PUBLISHED.items()), chunksize=1)
    json.dump([k for k, _ in E], open(os.path.join(ROOT, "data", "ensemble", "ensemble.json"), "w"), indent=1)
    json.dump({f: k for f, k, _ in F if k}, open(os.path.join(ROOT, "data", "feeders", "feeders.json"), "w"), indent=1)
    json.dump(dict(convergence=chk, ensemble=[i for _, i in E], feeders={f: i for f, _, i in F},
                   table34={f: dict(import_kwh=v[0], name=v[1], substation=v[2]) for f, v in PUBLISHED.items()}),
              open(os.path.join(ROOT, "results", "v2", "generalise_inputs.json"), "w"), indent=1)
    print("ensemble", len(E), "feeders used", [f for f, k, _ in F if k])
    for f, k, i in F:
        print(f, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in i.items()})
    for _, i in E[:5]:
        print(i)
