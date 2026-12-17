# One observation per kill: the attacking gang's ships (part "ship") and weapons (part "weapon"), with counts.
# Label: the alliance (or corporation, if none) that most of the attackers belong to.
# Usage: python3 prep_gangs.py DATADIR OUTPREFIX [min_attackers]
#   DATADIR holds eve_attackers.csv.gz (pull_attackers.py) and types.csv (build_reference.py).
import os, sys
import pandas as pd

d, out = sys.argv[1], sys.argv[2]
min_att = int(sys.argv[3]) if len(sys.argv) > 3 else 5
a = pd.read_csv(os.path.join(d, "eve_attackers.csv.gz"))
a = a[a.groupby("killmail_id")["character_id"].transform("size") >= min_att]
names = pd.read_csv(os.path.join(d, "types.csv")).set_index("type_id")["name"]
a["ship"] = names.reindex(a.ship_type_id).values
a["weapon"] = names.reindex(a.weapon_type_id).values
ships = a.dropna(subset=["ship"]).groupby(["killmail_id", "ship"]).size().rename("count").reset_index().rename(columns={"ship": "item"})
ships["part"] = "ship"
# A weapon equal to the ship means the hit came from the hull itself (or drones/fighters reported as the ship); skip those.
w = a[a.weapon.notna() & (a.weapon_type_id != a.ship_type_id)]
weapons = w.groupby(["killmail_id", "weapon"]).size().rename("count").reset_index().rename(columns={"weapon": "item"})
weapons["part"] = "weapon"
items = pd.concat([ships, weapons]).rename(columns={"killmail_id": "obs"})[["obs", "part", "item", "count"]]
grp = a.alliance_id.fillna(a.corporation_id).astype("Int64").astype(str)
info = a.assign(grp=grp).groupby("killmail_id").agg(
    time=("time", "first"), solar_system_id=("solar_system_id", "first"),
    victim_ship_type_id=("victim_ship_type_id", "first"), n_attackers=("character_id", "size"),
    label=("grp", lambda s: s.mode().iloc[0])).reset_index().rename(columns={"killmail_id": "obs"})
info["date"] = info.time.str[:10]
info = info[info.obs.isin(items.obs)]
items.to_csv(out + "_items.csv", index=False)
info.to_csv(out + "_info.csv", index=False)
print(f"{len(info)} kills with {min_att}+ player attackers, {ships['item'].nunique()} hulls, {weapons['item'].nunique()} weapons")
