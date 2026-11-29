"""Download DPDC/PGCB substation locations near the study feeder from OpenStreetMap (Overpass API, ODbL).
Writes data/raw_osm/substations.json and appends to data/raw_osm/download_log.txt."""
import json, os, sys, time, urllib.request, urllib.parse, datetime

QUERY = '[out:json][timeout:90];(nwr["power"="substation"](23.60,90.42,23.72,90.56););out center tags;'
URLS = ["https://overpass-api.de/api/interpreter", "https://overpass.kumi.systems/api/interpreter"]


def main(root):
    out = os.path.join(root, "data", "raw_osm"); os.makedirs(out, exist_ok=True)
    d = None
    for attempt in range(6):                     # the public Overpass servers are often busy
        URL = URLS[attempt % len(URLS)]
        try:
            req = urllib.request.Request(URL, data=urllib.parse.urlencode({"data": QUERY}).encode(),
                                         headers={"User-Agent": "research-download/1.0"})
            with urllib.request.urlopen(req, timeout=180) as r:
                d = json.loads(r.read().decode("utf8"))
            break
        except Exception as e:
            print("retry", URL, e); time.sleep(10)
    if d is None:
        raise RuntimeError("Overpass download failed")
    with open(os.path.join(out, "substations.json"), "w", encoding="utf8") as f:
        json.dump(d, f, indent=1)
    with open(os.path.join(out, "download_log.txt"), "a", encoding="utf8") as f:
        f.write(f"{datetime.date.today()}  {URL}  query={QUERY}  elements={len(d['elements'])}\n")
    print(len(d["elements"]), "substations")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
