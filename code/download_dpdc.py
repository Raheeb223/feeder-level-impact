"""Download the publicly shared DPDC GIS layers (ArcGIS Online, access = public).

Layers (owner of the public items: DPDC GIS team account on ArcGIS Online):
  DistributionTransformer_Alif_gdb   - 11/0.4 kV distribution transformers (kVA, %Z, vector group, losses, location, feeder)
  FeederWisePole_Local_Table         - poles with feeder ID and location
  DPDC_FeederWiseCableLength_AGOL    - feeder-wise totals of 11 kV cable / HT service cable / LT cable length
  FeederWiseData                     - feeder-wise DT count and consumer count
Raw JSON is written to data/raw_dpdc/ with a download log (date, URL, record count).
"""
import json, os, sys, time, urllib.request, urllib.parse, datetime

BASE = "https://services9.arcgis.com/JrBT6JVVu83wFjjB/arcgis/rest/services"
LAYERS = {
    "dt": "DistributionTransformer_Alif_gdb",
    "pole": "FeederWisePole_Local_Table",
    "cablelen": "DPDC_FeederWiseCableLength_AGOL",
    "feederdata": "FeederWiseData",
    "feederpoly": "DPDC_FeederPoly_Algorithm_Final_gdb",
}


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "research-download/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode("utf8"))


def fetch(service, geometry=False, page=2000):
    url0 = f"{BASE}/{service}/FeatureServer/0"
    meta = get(url0 + "?f=json")
    page = min(page, meta.get("maxRecordCount", page))
    n = get(url0 + "/query?where=1%3D1&returnCountOnly=true&f=json")["count"]
    feats, off = [], 0
    while off < n:
        q = {"where": "1=1", "outFields": "*", "returnGeometry": "true" if geometry else "false",
             "resultOffset": off, "resultRecordCount": page, "orderByFields": meta.get("objectIdField", "OBJECTID"),
             "outSR": 4326, "f": "json"}
        d = get(url0 + "/query?" + urllib.parse.urlencode(q))
        if "error" in d:
            raise RuntimeError(d["error"])
        feats += d["features"]
        off += page
        time.sleep(0.3)
    return meta, feats, n, url0


def main(root):
    out = os.path.join(root, "data", "raw_dpdc")
    os.makedirs(out, exist_ok=True)
    log = []
    which = sys.argv[2:] or list(LAYERS)
    for key in which:
        svc = LAYERS[key]
        meta, feats, n, url0 = fetch(svc, geometry=(key == "feederpoly"))
        with open(os.path.join(out, f"{key}.json"), "w", encoding="utf8") as f:
            json.dump({"service": svc, "url": url0, "fields": meta.get("fields"), "features": feats}, f)
        log.append(f"{datetime.date.today()}  {url0}  count={n}  downloaded={len(feats)}")
        print(log[-1])
    with open(os.path.join(out, "download_log.txt"), "a", encoding="utf8") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
