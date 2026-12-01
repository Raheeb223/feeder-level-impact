"""Reconstruct a GIS-parameterised DPDC 11 kV feeder from the public DPDC GIS layers.

What is real (DPDC GIS): DT ratings, %Z, no-load and copper losses, vector group, consumer counts,
the pole each DT hangs from, and pole/DT coordinates. Substation location: OpenStreetMap.
What is reconstructed: line connectivity. The public layers carry no conductor connectivity
(FromPoleID is blank for 119,183 of 119,185 poles), so the route is taken as the Euclidean minimum
spanning tree (MST) of the feeder's poles. The MST is a subgraph of the Delaunay triangulation,
rooted at the substation and pruned to the paths that reach a DT pole.
Outputs in data/feeder/: buses.csv, lines.csv, dts.csv, selection.csv, reconstruction_summary.json
"""
import json, os, sys, math, collections
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order

R_EARTH = 6371008.8          # m, mean Earth radius (IUGG)
OSM_SUBSTATION_WAY = 148114253   # "Matuail Substation, DPDC" (OpenStreetMap)


def load(root):
    raw = os.path.join(root, "data", "raw_dpdc")
    dt = [f["attributes"] for f in json.load(open(os.path.join(raw, "dt.json"), encoding="utf8"))["features"]]
    po = [f["attributes"] for f in json.load(open(os.path.join(raw, "pole.json"), encoding="utf8"))["features"]]
    cl = {f["attributes"]["FeederID"]: f["attributes"]
          for f in json.load(open(os.path.join(raw, "cablelen.json"), encoding="utf8"))["features"]}
    osm = json.load(open(os.path.join(root, "data", "raw_osm", "substations.json"), encoding="utf8"))
    return dt, po, cl, osm


def select_feeder(dt, po, cl):
    """Selection criteria (stated in the paper):
    (1) 30-60 DTs (a typical DPDC feeder; the median is 24 DTs per feeder in the GIS);
    (2) every DT has a FromPole that is a GIS pole of the same feeder (complete attachment data);
    (3) at least 3 GIS poles per DT (pole coverage good enough to trace the route);
    (4) 11 kV underground cable < 10 % of the traced route (mainly overhead);
    (5) among those, the feeder with the most GIS poles."""
    pf = collections.defaultdict(list)
    for p in po:
        pf[p["FeederID"]].append(p)
    df = collections.defaultdict(list)
    for a in dt:
        df[a["FeederID"]].append(a)
    rows = []
    for fid, L in df.items():
        if not fid or "IC" in fid:          # incomer/station-service transformers
            continue
        poles = pf.get(fid, [])
        pid = {p["PoleID"] for p in poles}
        n = len(L)
        att = sum(1 for a in L if a["FromPole"] in pid)
        cab = (cl.get(fid, {}).get("SUM_Cable11Kv") or 0) + (cl.get(fid, {}).get("SUM_HTS11kv") or 0)
        rows.append(dict(FeederID=fid, Name=L[0]["FeederName"], nDT=n, kVA=sum(a["CapacityinKVA"] for a in L),
                         consumers=sum(a["ConsumerCount"] or 0 for a in L), attached=att, poles=len(poles),
                         cable11_m=cab, NOCS=L[0]["NOCS"]))
    ok = [r for r in rows if 30 <= r["nDT"] <= 60 and r["attached"] == r["nDT"] and r["poles"] >= 3 * r["nDT"]]
    return rows, ok


def project(lon, lat, lon0, lat0):
    x = R_EARTH * math.cos(math.radians(lat0)) * np.radians(np.asarray(lon) - lon0)
    y = R_EARTH * np.radians(np.asarray(lat) - lat0)
    return x, y


def reconstruct(fid, dt, po, osm, root_lonlat=None, wsigma=0.0, rng=None):
    """root_lonlat: substation position (default: the OSM centroid of Matuail). wsigma: sd of the lognormal
    factor on the edge weights of the spanning tree (0 = MST; > 0 gives a random plausible tree)."""
    poles = {}
    for p in po:
        if p["FeederID"] == fid and p["LocationCodeX"] and p["LocationCodeY"]:
            poles.setdefault(p["PoleID"].strip(), (p["LocationCodeX"], p["LocationCodeY"]))
    dts = [a for a in dt if a["FeederID"] == fid]
    sub = [e for e in osm["elements"] if e["id"] == OSM_SUBSTATION_WAY][0]
    slon, slat = root_lonlat if root_lonlat else (sub["center"]["lon"], sub["center"]["lat"])
    # nodes: substation (0) + unique pole locations
    keys = list(poles)
    lon = np.array([slon] + [poles[k][0] for k in keys]); lat = np.array([slat] + [poles[k][1] for k in keys])
    x, y = project(lon, lat, slon, slat)
    xy = np.c_[x, y]
    # merge coincident poles (< 1 m apart)
    _, first, inv = np.unique(np.round(xy, 0), axis=0, return_index=True, return_inverse=True)
    inv = inv.ravel()
    node_of_pole = {k: int(inv[i + 1]) for i, k in enumerate(keys)}
    root = int(inv[0])
    P = xy[first]
    tri = Delaunay(P)
    e = set()
    for s in tri.simplices:
        for i in range(3):
            a, b = sorted((s[i], s[(i + 1) % 3]))
            e.add((a, b))
    e = np.array(sorted(e))
    w = np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T)
    wt = w if wsigma == 0 else w * np.exp(rng.normal(0.0, wsigma, len(w)))
    G = coo_matrix((wt, (e[:, 0], e[:, 1])), shape=(len(P), len(P)))
    T = minimum_spanning_tree(G)
    T = T + T.T
    order, pred = breadth_first_order(T, root, directed=False, return_predecessors=True)
    # keep only nodes on root->DT paths
    dt_nodes = collections.defaultdict(list)
    for a in dts:
        dt_nodes[node_of_pole[a["FromPole"].strip()]].append(a)
    keep = set([root])
    for n in dt_nodes:
        while n != root and n not in keep:
            keep.add(n); n = pred[n]
    children = collections.defaultdict(list)
    for n in keep:
        if n != root:
            children[pred[n]].append(n)
    # collapse chains: a node is kept as a bus if it is the root, a DT pole or a branch point
    is_bus = {n for n in keep if n == root or n in dt_nodes or len(children[n]) != 1}
    bus_id = {}
    for n in [m for m in order if m in is_bus]:
        bus_id[n] = len(bus_id)
    lines, spans = [], []
    for n in is_bus:
        if n == root:
            continue
        L, m, nspan = 0.0, n, 0
        while True:
            p = pred[m]
            d = float(np.hypot(*(P[m] - P[p])))
            L += d; spans.append(d); nspan += 1
            m = p
            if m in is_bus:
                break
        lines.append((bus_id[m], bus_id[n], L, nspan))
    lines.sort(key=lambda r: r[1])
    buses = [(bus_id[n], P[n, 0], P[n, 1], "substation" if n == root else ("dt" if n in dt_nodes else "junction"))
             for n in sorted(bus_id, key=bus_id.get)]
    dtrows = []
    for n, L in dt_nodes.items():
        for a in L:
            dtrows.append(dict(bus=bus_id[n], name=a["DTCCode"] or a["Name"], kVA=a["CapacityinKVA"],
                               Zpct=float(str(a["Impedance"]).replace("%", "")), NLL_W=a["NoLoadLossesW"],
                               CuL_W=float(a["CopperLosses"]), consumers=a["ConsumerCount"] or 0,
                               imag_pct=a["MagnetizingCurrent"], dTO_R=a["TemperatureRisingOil"], dW_R=a["TemperatureRisingWDG"],
                               vector=a["VectorGroup"], mounting=a["TransformerMounting"], phase=a["Phase"]))
    summ = dict(feeder=fid, name=dts[0]["FeederName"], substation_osm_way=OSM_SUBSTATION_WAY,
                substation_lonlat=[slon, slat], poles_gis=len(poles), nodes_after_merge=len(P),
                nodes_kept=len(keep), buses=len(buses), lines=len(lines),
                route_length_km=sum(l[2] for l in lines) / 1e3, span_median_m=float(np.median(spans)),
                span_p95_m=float(np.percentile(spans, 95)), span_max_m=float(np.max(spans)),
                first_span_m=float([l[2] for l in lines if l[0] == 0][0]) if any(l[0] == 0 for l in lines) else None,
                nDT=len(dtrows), kVA=sum(d["kVA"] for d in dtrows))
    return buses, lines, dtrows, summ


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf8") as f:
        f.write(",".join(header) + "\n")
        for r in rows:
            f.write(",".join(str(v) for v in r) + "\n")


def main(root):
    dt, po, cl, osm = load(root)
    rows, ok = select_feeder(dt, po, cl)
    best = max(ok, key=lambda r: r["poles"])
    out = os.path.join(root, "data", "feeder"); os.makedirs(out, exist_ok=True)
    keys = list(rows[0])
    write_csv(os.path.join(out, "selection.csv"), keys + ["candidate", "selected"],
              [[str(r[k]).replace(",", ";") for k in keys] + [int(r in ok), int(r is best)] for r in rows])
    buses, lines, dtrows, summ = reconstruct(best["FeederID"], dt, po, osm)
    route = summ["route_length_km"] * 1e3
    summ["cable11_m"] = best["cable11_m"]; summ["cable_share_route"] = best["cable11_m"] / route
    summ["n_candidates"] = len(ok); summ["n_feeders_gis"] = len(rows)
    assert summ["cable_share_route"] < 0.10, "criterion (4) violated"
    write_csv(os.path.join(out, "buses.csv"), ["bus", "x_m", "y_m", "type"], buses)
    write_csv(os.path.join(out, "lines.csv"), ["from", "to", "length_m", "spans"], lines)
    k = list(dtrows[0])
    write_csv(os.path.join(out, "dts.csv"), k, [[str(d[c]).replace(",", ";") for c in k] for d in dtrows])
    json.dump(summ, open(os.path.join(out, "reconstruction_summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
