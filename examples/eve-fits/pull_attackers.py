# Pull EVE Ref daily killmail dumps and keep the attacking side: one row per attacker.
# Usage: python3 pull_attackers.py START END OUTPREFIX   (dates as YYYY-MM-DD)
import concurrent.futures as cf, csv, datetime as dt, gzip, io, json, sys, tarfile, urllib.request

start, end, out = sys.argv[1:4]

def day(d):
    url = f"https://data.everef.net/killmails/{d.year}/killmails-{d.isoformat()}.tar.bz2"
    err = None
    for _ in range(4):
        try:
            raw = urllib.request.urlopen(url, timeout=120).read()
            break
        except Exception as e:
            err = e
    else:
        return d, [], str(err)
    rows = []
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:bz2") as tf:
        for m in tf:
            if not m.isfile():
                continue
            k = json.load(tf.extractfile(m))
            v = k.get("victim", {})
            for a in k.get("attackers", []):
                if not a.get("character_id"):
                    continue  # NPCs and structures
                rows.append([k["killmail_id"], k["killmail_time"], k.get("solar_system_id"), v.get("ship_type_id"),
                             a.get("character_id"), a.get("corporation_id"), a.get("alliance_id"),
                             a.get("ship_type_id"), a.get("weapon_type_id"), a.get("damage_done"), a.get("final_blow")])
    return d, rows, None

d0, d1 = dt.date.fromisoformat(start), dt.date.fromisoformat(end)
days = [d0 + dt.timedelta(i) for i in range((d1 - d0).days + 1)]
with gzip.open(out + "_attackers.csv.gz", "wt", newline="") as f, cf.ThreadPoolExecutor(6) as ex:
    w = csv.writer(f)
    w.writerow(["killmail_id", "time", "solar_system_id", "victim_ship_type_id", "character_id", "corporation_id",
                "alliance_id", "ship_type_id", "weapon_type_id", "damage_done", "final_blow"])
    for d, rows, err in ex.map(day, days):
        w.writerows(rows)
        print(d, len(rows), err or "", flush=True)
