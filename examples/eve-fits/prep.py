# Reshape pulled fittings of one hull into lineagedp's long format.
# Usage: python3 prep.py DATADIR SHIP_TYPE_ID OUTPREFIX
#   DATADIR holds eve_fits_kills.csv.gz, eve_fits_items.csv.gz (from pull_fits.py),
#   types.csv and systems.csv (from build_reference.py).
# Writes OUTPREFIX_items.csv (obs, part, item, count) and OUTPREFIX_info.csv (one row per fit).
import os, sys
import pandas as pd

d, ship, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
k = pd.read_csv(os.path.join(d, "eve_fits_kills.csv.gz"))
k = k[k.ship_type_id == ship]
it = pd.read_csv(os.path.join(d, "eve_fits_items.csv.gz"))
it = it[it.killmail_id.isin(k.killmail_id)]
t = pd.read_csv(os.path.join(d, "types.csv")).set_index("type_id")
it["item"] = t.loc[it.type_id, "name"].values
# Drop loaded charges (ammo, scripts, category 8): the fit is what is fitted, not what is loaded.
it = it[t.loc[it.type_id, "category_id"].values != 8]
it = it[it.part != "sub"]
it = it.groupby(["killmail_id", "part", "item"], as_index=False)["count"].sum()
it = it.rename(columns={"killmail_id": "obs"})
k = k[k.killmail_id.isin(it.obs)].copy()
k["space"] = pd.read_csv(os.path.join(d, "systems.csv")).set_index("solar_system_id").reindex(k.solar_system_id)["space"].values
k["date"] = k.time.str[:10]
it.to_csv(out + "_items.csv", index=False)
k.to_csv(out + "_info.csv", index=False)
print(f"{len(k)} fits, {it['item'].nunique()} distinct modules")
