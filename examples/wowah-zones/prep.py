# Reshape WoW Avatar History snapshots into lineagedp's long format:
# one observation per avatar-week at the level cap, items = zones visited that week (presence, count 1).
# Usage: python3 prep.py wowah_observations.parquet OUTPREFIX [per_week]
#   per_week (default 250) subsamples observations per week; 0 keeps them all.
import sys
import pandas as pd

src, out = sys.argv[1], sys.argv[2]
per_week = int(sys.argv[3]) if len(sys.argv) > 3 else 250
df = pd.read_parquet(src, columns=["timestamp", "avatar_id", "level", "class", "zone"])
cap = pd.Series(60, index=df.index)
cap[df.timestamp >= "2007-01-16"] = 70  # The Burning Crusade
cap[df.timestamp >= "2008-11-13"] = 80  # Wrath of the Lich King
df = df[df.level == cap].copy()
df["week"] = (df.timestamp - pd.Timestamp("2006-01-02")).dt.days // 7
df["obs"] = df.avatar_id.astype(str) + "_" + df.week.astype(str)
snaps = df.groupby(["obs", "zone"]).size().rename("snapshots").reset_index()
snaps = snaps[snaps.groupby("obs")["snapshots"].transform("sum") >= 12]  # 2+ hours at the cap that week
info = df[df.obs.isin(snaps.obs)].groupby("obs").agg(
    avatar_id=("avatar_id", "first"), week=("week", "first"), cls=("class", "first")).reset_index()
if per_week > 0:
    info = info.sample(frac=1, random_state=1).groupby("week").head(per_week).sort_values(["week", "obs"])
info["date"] = (pd.Timestamp("2006-01-02") + pd.to_timedelta(info.week * 7, unit="D")).dt.date.astype(str)
# Presence, not snapshot counts: raw counts (hundreds per zone) make every player-week its own lineage.
items = snaps[snaps.obs.isin(info.obs)].rename(columns={"zone": "item"})[["obs", "item"]].assign(count=1)
items.to_csv(out + "_items.csv", index=False)
info.to_csv(out + "_info.csv", index=False)
print(f"{len(info)} player-weeks, {items['item'].nunique()} zones")
