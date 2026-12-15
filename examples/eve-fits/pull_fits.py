# Pull EVE Ref daily killmail dumps and keep victim fittings (fitted + drone bay), one CSV row per item.
import sys, tarfile, json, io, csv, gzip, datetime as dt, urllib.request, concurrent.futures as cf, os
start, end, out = sys.argv[1], sys.argv[2], sys.argv[3]
SLOT = {}
for f in range(11,19): SLOT[f]="low"
for f in range(19,27): SLOT[f]="mid"
for f in range(27,35): SLOT[f]="high"
for f in range(92,100): SLOT[f]="rig"
for f in range(125,133): SLOT[f]="sub"
SLOT[87]="drone"
def day(d):
    url=f"https://data.everef.net/killmails/{d.year}/killmails-{d.isoformat()}.tar.bz2"
    for t in range(4):
        try:
            raw=urllib.request.urlopen(url,timeout=120).read(); break
        except Exception as e:
            err=e
    else:
        return d, [], [], str(err)
    kms=[];items=[]
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:bz2") as tf:
        for m in tf:
            if not m.isfile(): continue
            k=json.load(tf.extractfile(m)); v=k.get("victim",{})
            if not v.get("character_id"): continue
            fit={}
            for it in v.get("items",[]):
                s=SLOT.get(it.get("flag"))
                if not s: continue
                q=it.get("quantity_destroyed",0)+it.get("quantity_dropped",0)
                key=(s,it["item_type_id"]); fit[key]=fit.get(key,0)+q
            if not fit: continue
            kms.append([k["killmail_id"],k["killmail_time"],v["ship_type_id"],v.get("character_id"),v.get("corporation_id"),v.get("alliance_id"),len(k.get("attackers",[])),k.get("solar_system_id")])
            items+= [[k["killmail_id"],p,t,q] for (p,t),q in fit.items()]
    return d, kms, items, None
d0=dt.date.fromisoformat(start); d1=dt.date.fromisoformat(end)
days=[d0+dt.timedelta(i) for i in range((d1-d0).days+1)]
with gzip.open(out+"_kills.csv.gz","wt",newline="") as fk, gzip.open(out+"_items.csv.gz","wt",newline="") as fi, cf.ThreadPoolExecutor(6) as ex:
    wk=csv.writer(fk); wi=csv.writer(fi)
    wk.writerow(["killmail_id","time","ship_type_id","character_id","corporation_id","alliance_id","n_attackers","solar_system_id"])
    wi.writerow(["killmail_id","part","type_id","count"])
    for d,kms,items,err in ex.map(day,days):
        wk.writerows(kms); wi.writerows(items); print(d,len(kms),err or "",flush=True)
