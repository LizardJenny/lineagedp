# Build types.csv (type id -> name, group, category) and systems.csv (system -> space class)
# from the EVE Ref reference data: https://data.everef.net/reference-data/reference-data-latest.tar.xz
# Usage: python3 build_reference.py reference-data-latest.tar.xz OUTDIR
import csv, json, sys, tarfile, os

src, out = sys.argv[1], sys.argv[2]
with tarfile.open(src) as tf:
    load = lambda n: json.load(tf.extractfile(n))
    types, groups, systems = load("types.json"), load("groups.json"), load("solar_systems.json")

en = lambda x: x.get("en") if isinstance(x, dict) else x
with open(os.path.join(out, "types.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["type_id", "name", "group_id", "group", "category_id"])
    for k, v in types.items():
        g = groups.get(str(v.get("group_id")), {})
        w.writerow([k, en(v.get("name")), v.get("group_id"), en(g.get("name")), g.get("category_id")])

with open(os.path.join(out, "systems.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["solar_system_id", "space"])
    for v in systems.values():
        sid, sec = v["solar_system_id"], v.get("security_status", 0)
        space = "wormhole" if sid >= 31000000 else "highsec" if sec >= 0.45 else "lowsec" if sec > 0 else "nullsec"
        w.writerow([sid, space])
