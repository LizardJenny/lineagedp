#!/usr/bin/env python3
"""Pull World of Warcraft builds from the Warcraft Logs v2 API into lineagedp's format.

Standard library only. Two routes, both ending in items.csv + obs.csv:

    python wcl.py zones                                   # zone and encounter ids

    # Raw reports: broad, and follows the same characters over time
    python wcl.py discover --zone 44 --start 2026-09-01   # list the zone's reports
    python wcl.py fetch --top-guilds 300                  # talents/gear of every boss pull
    python wcl.py convert-reports --unit boss-day

    # Rankings: top parses only
    python wcl.py pull --zone 44
    python wcl.py convert

Credentials come from the environment variables WCL_CLIENT_ID and WCL_CLIENT_SECRET (or from a
file given with --env, holding KEY=value lines). Create a client at
https://www.warcraftlogs.com/api/clients/. Never commit them.

`pull` saves every API answer as raw JSON under <out>/raw/ and skips files that already exist, so an
interrupted pull picks up where it stopped. It waits out the hourly points limit when it gets close.
"""

import argparse
import base64
import csv
import datetime as dt
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

TOKEN_URL = "https://www.warcraftlogs.com/oauth/token"
API_URL = "https://www.warcraftlogs.com/api/v2/client"

# Specs ranked by healing rather than damage. Slugs as Warcraft Logs writes them.
HEALERS = {
    ("Druid", "Restoration"), ("Shaman", "Restoration"), ("Paladin", "Holy"), ("Priest", "Holy"),
    ("Priest", "Discipline"), ("Monk", "Mistweaver"), ("Evoker", "Preservation"),
}

DIFFICULTY = {"lfr": 1, "normal": 3, "heroic": 4, "mythic": 5}


# ---------------------------------------------------------------- API access

def load_env(path):
    if not path:
        return
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, value = line.split("=", 1)
            os.environ.setdefault(key.strip(), value.strip().strip('"').strip("'"))


class Client:
    def __init__(self, client_id, client_secret, min_points_left=200, verbose=True):
        self.client_id = client_id
        self.client_secret = client_secret
        self.min_points_left = min_points_left
        self.verbose = verbose
        self.token = None
        self.calls = 0

    def _post(self, url, data, headers, tries=5):
        for attempt in range(tries):
            req = urllib.request.Request(url, data=data, headers=headers, method="POST")
            try:
                with urllib.request.urlopen(req, timeout=120) as resp:
                    return json.loads(resp.read().decode("utf-8"))
            except urllib.error.HTTPError as e:
                if e.code == 429:
                    wait = int(e.headers.get("Retry-After") or 60)
                    self.log(f"rate limited, waiting {wait}s")
                    time.sleep(wait)
                elif e.code >= 500 and attempt < tries - 1:
                    time.sleep(2 ** attempt * 5)
                else:
                    body = e.read().decode("utf-8", "replace")[:500]
                    raise RuntimeError(f"HTTP {e.code} from {url}: {body}") from None
            except urllib.error.URLError:
                if attempt == tries - 1:
                    raise
                time.sleep(2 ** attempt * 5)
        raise RuntimeError(f"gave up on {url} after {tries} tries")

    def authenticate(self):
        basic = base64.b64encode(f"{self.client_id}:{self.client_secret}".encode()).decode()
        out = self._post(
            TOKEN_URL,
            urllib.parse.urlencode({"grant_type": "client_credentials"}).encode(),
            {"Authorization": f"Basic {basic}", "Content-Type": "application/x-www-form-urlencoded"},
        )
        self.token = out["access_token"]

    def query(self, query, variables=None):
        if self.token is None:
            self.authenticate()
        body = json.dumps({"query": query, "variables": variables or {}}).encode()
        out = self._post(API_URL, body, {
            "Authorization": f"Bearer {self.token}", "Content-Type": "application/json"})
        self.calls += 1
        if out.get("errors"):
            raise RuntimeError("GraphQL errors: " + json.dumps(out["errors"])[:1000])
        return out["data"]

    def rate_limit(self):
        return self.query(
            "{ rateLimitData { limitPerHour pointsSpentThisHour pointsResetIn } }")["rateLimitData"]

    def wait_for_points(self):
        rl = self.rate_limit()
        left = rl["limitPerHour"] - rl["pointsSpentThisHour"]
        self.log(f"points: {rl['pointsSpentThisHour']:.0f}/{rl['limitPerHour']} spent, "
                 f"reset in {rl['pointsResetIn']}s")
        if left < self.min_points_left:
            wait = int(rl["pointsResetIn"]) + 5
            self.log(f"close to the hourly limit, sleeping {wait}s")
            time.sleep(wait)

    def log(self, msg):
        if self.verbose:
            print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", file=sys.stderr, flush=True)


def client_from_env(args):
    load_env(args.env)
    cid, secret = os.environ.get("WCL_CLIENT_ID"), os.environ.get("WCL_CLIENT_SECRET")
    if not cid or not secret:
        sys.exit("Set WCL_CLIENT_ID and WCL_CLIENT_SECRET (or pass --env FILE). "
                 "Create a client at https://www.warcraftlogs.com/api/clients/")
    return Client(cid, secret, min_points_left=args.min_points)


# ---------------------------------------------------------------- queries

ZONES_Q = """
{ worldData {
    expansions { id name zones { id name frozen
      difficulties { id name }
      partitions { id name compactName default }
      encounters { id name } } }
    classes { id name slug specs { id name slug } } } }
"""

RANKINGS_Q = """
query($enc: Int!, $diff: Int, $metric: CharacterRankingMetricType, $cls: String, $spec: String,
      $page: Int, $partition: Int) {
  worldData { encounter(id: $enc) {
    characterRankings(difficulty: $diff, metric: $metric, className: $cls, specName: $spec,
                      page: $page, partition: $partition, includeCombatantInfo: true)
  } } }
"""


def cmd_zones(args):
    client = client_from_env(args)
    data = client.query(ZONES_Q)["worldData"]
    if args.json:
        print(json.dumps(data, indent=1))
        return
    for exp in sorted(data["expansions"], key=lambda e: e["id"]):
        print(f"{exp['id']:>4}  {exp['name']}")
        for z in sorted(exp["zones"] or [], key=lambda z: z["id"]):
            frozen = " (frozen)" if z.get("frozen") else ""
            print(f"      zone {z['id']:>4}  {z['name']}{frozen}")
            for p in z.get("partitions") or []:
                print(f"                 partition {p['id']}: {p['name']}"
                      + (" (default)" if p.get("default") else ""))
            for e in z.get("encounters") or []:
                print(f"                 encounter {e['id']:>6}  {e['name']}")


def find_zone(world, zone_id):
    for exp in world["expansions"]:
        for z in exp["zones"] or []:
            if z["id"] == zone_id:
                return z
    sys.exit(f"zone {zone_id} not found; run `python wcl.py zones` to list them")


def cmd_pull(args):
    client = client_from_env(args)
    raw = os.path.join(args.out, "raw")
    os.makedirs(raw, exist_ok=True)

    world_path = os.path.join(args.out, "world.json")
    if os.path.exists(world_path):
        with open(world_path, encoding="utf-8") as f:
            world = json.load(f)
    else:
        world = client.query(ZONES_Q)["worldData"]
        with open(world_path, "w", encoding="utf-8") as f:
            json.dump(world, f)

    zone = find_zone(world, args.zone)
    encounters = zone["encounters"] or []
    if args.encounters:
        keep = {int(x) for x in args.encounters.split(",")}
        encounters = [e for e in encounters if e["id"] in keep]
    specs = [(c["slug"], s["slug"], c["name"], s["name"])
             for c in world["classes"] for s in c["specs"]]
    if args.specs:
        keep = {x.strip().lower() for x in args.specs.split(",")}
        specs = [s for s in specs if f"{s[0]}-{s[1]}".lower() in keep or s[0].lower() in keep]
    diff = DIFFICULTY.get(str(args.difficulty).lower(), None) or int(args.difficulty)

    jobs = [(e, s) for e in encounters for s in specs]
    client.log(f"zone {zone['id']} {zone['name']}: {len(encounters)} encounters x {len(specs)} specs, "
               f"up to {args.pages} page(s) each")
    client.wait_for_points()
    for i, (enc, (cls, spec, cname, sname)) in enumerate(jobs, 1):
        metric = args.metric or ("hps" if (cname, sname) in HEALERS else "dps")
        for page in range(1, args.pages + 1):
            name = f"z{zone['id']}_e{enc['id']}_d{diff}_p{args.partition or 0}_{cls}-{spec}_{metric}_pg{page}.json"
            path = os.path.join(raw, name)
            if os.path.exists(path):
                with open(path, encoding="utf-8") as f:
                    more = json.load(f).get("hasMorePages", False)
                if not more:
                    break
                continue
            if client.calls and client.calls % 20 == 0:
                client.wait_for_points()
            out = client.query(RANKINGS_Q, {
                "enc": enc["id"], "diff": diff, "metric": metric, "cls": cls, "spec": spec,
                "page": page, "partition": args.partition})
            ranks = out["worldData"]["encounter"]["characterRankings"]
            if isinstance(ranks, str):
                ranks = json.loads(ranks)
            ranks["_query"] = {"zone": zone["id"], "encounter": enc["id"], "encounterName": enc["name"],
                               "difficulty": diff, "class": cname, "spec": sname, "metric": metric,
                               "page": page, "partition": args.partition}
            tmp = path + ".tmp"
            with open(tmp, "w", encoding="utf-8") as f:
                json.dump(ranks, f)
            os.replace(tmp, path)
            n = len(ranks.get("rankings") or [])
            client.log(f"[{i}/{len(jobs)}] {enc['name']} {cname} {sname} page {page}: {n} rankings")
            if not ranks.get("hasMorePages"):
                break
    client.wait_for_points()
    client.log("pull done; run `python wcl.py convert --out " + args.out + "`")


# ---------------------------------------------------------------- raw reports

# Blizzard specialization ids, as CombatantInfo events give them in `specID`.
SPECS = {
    250: ("Death Knight", "Blood"), 251: ("Death Knight", "Frost"), 252: ("Death Knight", "Unholy"),
    577: ("Demon Hunter", "Havoc"), 581: ("Demon Hunter", "Vengeance"),
    102: ("Druid", "Balance"), 103: ("Druid", "Feral"), 104: ("Druid", "Guardian"),
    105: ("Druid", "Restoration"),
    1467: ("Evoker", "Devastation"), 1468: ("Evoker", "Preservation"), 1473: ("Evoker", "Augmentation"),
    253: ("Hunter", "Beast Mastery"), 254: ("Hunter", "Marksmanship"), 255: ("Hunter", "Survival"),
    62: ("Mage", "Arcane"), 63: ("Mage", "Fire"), 64: ("Mage", "Frost"),
    268: ("Monk", "Brewmaster"), 269: ("Monk", "Windwalker"), 270: ("Monk", "Mistweaver"),
    65: ("Paladin", "Holy"), 66: ("Paladin", "Protection"), 70: ("Paladin", "Retribution"),
    256: ("Priest", "Discipline"), 257: ("Priest", "Holy"), 258: ("Priest", "Shadow"),
    259: ("Rogue", "Assassination"), 260: ("Rogue", "Outlaw"), 261: ("Rogue", "Subtlety"),
    262: ("Shaman", "Elemental"), 263: ("Shaman", "Enhancement"), 264: ("Shaman", "Restoration"),
    265: ("Warlock", "Affliction"), 266: ("Warlock", "Demonology"), 267: ("Warlock", "Destruction"),
    71: ("Warrior", "Arms"), 72: ("Warrior", "Fury"), 73: ("Warrior", "Protection"),
}

REPORTS_Q = """
query($zone: Int, $start: Float, $end: Float, $page: Int, $guild: Int) {
  reportData { reports(zoneID: $zone, startTime: $start, endTime: $end, page: $page, limit: 100,
                       guildID: $guild) {
    has_more_pages current_page last_page
    data { code startTime endTime zone { id }
           guild { id name server { slug region { slug } } } } } } }
"""

REPORT_Q = """
query($code: String!) {
  reportData { report(code: $code) {
    code startTime endTime region { slug }
    guild { id name server { slug region { slug } } }
    fights(killType: Encounters) { id encounterID name difficulty kill startTime endTime }
    masterData { actors(type: "Player") { id name server subType } } } } }
"""

EVENTS_Q = """
query($code: String!, $fights: [Int], $start: Float, $end: Float) {
  reportData { report(code: $code) {
    events(dataType: CombatantInfo, fightIDs: $fights, startTime: $start, endTime: $end, limit: 10000) {
      data nextPageTimestamp } } } }
"""


def _ms(day):
    return int(dt.datetime.strptime(day, "%Y-%m-%d").replace(tzinfo=dt.timezone.utc).timestamp() * 1000)


def _read_jsonl(path):
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def cmd_discover(args):
    """List reports for a zone and date range (one cheap query per 100 reports)."""
    client = client_from_env(args)
    path = os.path.join(args.out, "reports.jsonl")
    os.makedirs(args.out, exist_ok=True)
    have = {r["code"] for r in _read_jsonl(path)}
    guilds = [int(g) for g in args.guilds.split(",")] if args.guilds else [None]
    client.wait_for_points()
    with open(path, "a", encoding="utf-8") as f:
        for guild in guilds:
            for page in range(1, args.pages + 1):
                if client.calls and client.calls % 20 == 0:
                    client.wait_for_points()
                res = client.query(REPORTS_Q, {"zone": args.zone, "start": _ms(args.start),
                                               "end": _ms(args.end), "page": page, "guild": guild})
                res = res["reportData"]["reports"]
                new = [r for r in res["data"] if r["code"] not in have]
                for r in new:
                    have.add(r["code"])
                    f.write(json.dumps(r) + "\n")
                f.flush()
                client.log(f"guild {guild or 'any'} page {page}/{res.get('last_page')}: "
                           f"{len(new)} new reports, {len(have)} in total")
                if not res.get("has_more_pages"):
                    break


def pick_reports(reports, top_guilds, min_reports):
    """Reports to fetch: all of them, or only those of the guilds that logged most often, which
    gives the same characters week after week."""
    if not top_guilds and not min_reports:
        return reports
    count = {}
    for r in reports:
        g = (r.get("guild") or {}).get("id")
        if g:
            count[g] = count.get(g, 0) + 1
    ranked = sorted(count, key=lambda g: -count[g])
    keep = {g for g in ranked if count[g] >= (min_reports or 1)}
    if top_guilds:
        keep &= set(ranked[:top_guilds])
    return [r for r in reports if (r.get("guild") or {}).get("id") in keep]


def cmd_fetch(args):
    """For each discovered report: its boss fights, its players and their CombatantInfo events."""
    client = client_from_env(args)
    reports = pick_reports(_read_jsonl(os.path.join(args.out, "reports.jsonl")),
                           args.top_guilds, args.min_reports)
    rdir = os.path.join(args.out, "reports")
    os.makedirs(rdir, exist_ok=True)
    diff = None
    if args.difficulty:
        diff = DIFFICULTY.get(str(args.difficulty).lower(), None) or int(args.difficulty)
    client.log(f"{len(reports)} reports to fetch")
    client.wait_for_points()
    for i, r in enumerate(reports, 1):
        path = os.path.join(rdir, r["code"] + ".json")
        if os.path.exists(path):
            continue
        if client.calls and client.calls % 20 == 0:
            client.wait_for_points()
        rep = client.query(REPORT_Q, {"code": r["code"]})["reportData"]["report"]
        fights = [f for f in rep.get("fights") or []
                  if f.get("encounterID") and (diff is None or f.get("difficulty") == diff)]
        events = []
        if fights:
            start = min(f["startTime"] for f in fights)
            end = max(f["endTime"] for f in fights)
            ids = [f["id"] for f in fights]
            while start is not None:
                ev = client.query(EVENTS_Q, {"code": r["code"], "fights": ids, "start": start, "end": end})
                ev = ev["reportData"]["report"]["events"]
                data = ev.get("data") or []
                if isinstance(data, str):
                    data = json.loads(data)
                events.extend(data)
                start = ev.get("nextPageTimestamp")
        rep["fights"] = fights
        rep["combatantInfo"] = events
        tmp = path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(rep, f)
        os.replace(tmp, path)
        client.log(f"[{i}/{len(reports)}] {r['code']}: {len(fights)} boss pulls, {len(events)} combatant infos")
    client.wait_for_points()
    client.log("fetch done; run `python wcl.py convert-reports --out " + args.out + "`")


def _unit_key(unit, char, fight, day):
    if unit == "fight":
        return None
    if unit == "boss-day":
        return (char, fight.get("encounterID"), day)
    if unit == "day":
        return (char, day)
    if unit == "week":
        d = dt.date.fromisoformat(day)
        return (char, (d - dt.timedelta(days=d.weekday())).isoformat())
    raise ValueError(f"unknown unit {unit}")


REPORT_OBS_FIELDS = ["obs", "date", "label", "class", "spec", "character", "server", "region", "guild",
                     "report", "fight", "encounter", "encounter_name", "difficulty", "kill", "ilvl"]


def report_observations(rep, unit="boss-day"):
    """Yield (info, items) for one fetched report, one per player and boss pull, or the latest pull
    per `unit` (boss-day: per character, boss and day; day; week)."""
    fights = {f["id"]: f for f in rep.get("fights") or []}
    actors = {a["id"]: a for a in (rep.get("masterData") or {}).get("actors") or []}
    guild = rep.get("guild") or {}
    region = ((rep.get("region") or {}).get("slug")
              or (((guild.get("server") or {}).get("region")) or {}).get("slug") or "")
    latest = {}
    for ev in rep.get("combatantInfo") or []:
        fight = fights.get(ev.get("fight"))
        actor = actors.get(ev.get("sourceID"))
        if fight is None or actor is None:
            continue
        when = rep["startTime"] + fight["startTime"]
        day = _date(when)
        char = f"{actor['name']}-{actor.get('server', '')}-{region}"
        cls, spec = SPECS.get(ev.get("specID"), (actor.get("subType", ""), str(ev.get("specID", ""))))
        items = ranking_items(ev)
        if not items:
            continue
        ilvls = [g.get("itemLevel") for g in ev.get("gear") or [] if g.get("id") and g.get("itemLevel")]
        info = {
            "obs": f"{rep['code']}-{fight['id']}-{char}",
            "date": day, "label": f"{cls}-{spec}", "class": cls, "spec": spec,
            "character": char, "server": actor.get("server", ""), "region": region,
            "guild": guild.get("name", ""), "report": rep["code"], "fight": fight["id"],
            "encounter": fight.get("encounterID", ""), "encounter_name": fight.get("name", ""),
            "difficulty": fight.get("difficulty", ""), "kill": fight.get("kill", ""),
            "ilvl": round(sum(ilvls) / len(ilvls), 1) if ilvls else "",
        }
        key = _unit_key(unit, char, fight, day) or info["obs"]
        if key not in latest or when >= latest[key][0]:
            latest[key] = (when, info, items)
    for _, info, items in sorted(latest.values(), key=lambda x: x[0]):
        yield info, items


def convert_reports(rep_dir, out_dir, unit="boss-day"):
    os.makedirs(out_dir, exist_ok=True)
    files = sorted(f for f in os.listdir(rep_dir) if f.endswith(".json"))
    names, seen = {}, set()
    n_obs = n_rows = 0
    with open(os.path.join(out_dir, "items.csv"), "w", newline="", encoding="utf-8") as fi, \
         open(os.path.join(out_dir, "obs.csv"), "w", newline="", encoding="utf-8") as fo:
        wi = csv.writer(fi)
        wi.writerow(["obs", "item", "count", "part"])
        wo = csv.DictWriter(fo, fieldnames=REPORT_OBS_FIELDS)
        wo.writeheader()
        for fn in files:
            with open(os.path.join(rep_dir, fn), encoding="utf-8") as f:
                rep = json.load(f)
            for info, items in report_observations(rep, unit):
                if info["obs"] in seen:
                    continue
                seen.add(info["obs"])
                wo.writerow(info)
                n_obs += 1
                agg = {}
                for item, count, part, name in items:
                    agg[(item, part)] = agg.get((item, part), 0) + count
                    if name:
                        names.setdefault(item, name)
                for (item, part), count in agg.items():
                    wi.writerow([info["obs"], item, count, part])
                    n_rows += 1
    with open(os.path.join(out_dir, "item_names.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["item", "name"])
        for k in sorted(names):
            w.writerow([k, names[k]])
    return n_obs, n_rows


def cmd_convert_reports(args):
    n_obs, n_rows = convert_reports(os.path.join(args.out, "reports"), args.out, args.unit)
    print(f"{n_obs} observations, {n_rows} item rows -> {args.out}/items.csv, obs.csv, item_names.csv")


# ---------------------------------------------------------------- conversion

def _date(ms):
    return dt.datetime.fromtimestamp(ms / 1000, tz=dt.timezone.utc).date().isoformat()


def ranking_items(r):
    """Return [(item, count, part, name)] for one ranking. Handles the flat shape that rankings use
    (`talents`, `gear`) and the combatant-info shape (`combatantInfo.talentTree`, `.gear`)."""
    out = []
    ci = r.get("combatantInfo") or {}

    tree = ci.get("talentTree") or r.get("talentTree")
    if tree:
        for t in tree:
            node, entry, rank = t.get("nodeID"), t.get("id"), t.get("rank", 1)
            if entry is None or not rank:
                continue
            out.append((f"talent:{entry}", int(rank), "talents", t.get("name") or (f"node {node}" if node else "")))
    else:
        for t in r.get("talents") or ci.get("talents") or []:
            tid = t.get("talentID") or t.get("id")
            if tid is None:
                continue
            pts = t.get("points", t.get("rank", 1)) or 1
            out.append((f"talent:{tid}", int(pts), "talents", t.get("name", "")))

    for g in r.get("gear") or ci.get("gear") or []:
        gid = g.get("id")
        if not gid:
            continue
        out.append((f"item:{gid}", 1, "gear", g.get("name", "")))
        ench = g.get("permanentEnchant")
        if ench:
            out.append((f"enchant:{ench}", 1, "enchants", g.get("permanentEnchantName", "")))
        for gem in g.get("gems") or []:
            if gem.get("id"):
                out.append((f"gem:{gem['id']}", 1, "gems", gem.get("name", "")))
    return out


def ranking_info(r, q):
    report = r.get("report") or {}
    server = r.get("server") or {}
    start = r.get("startTime") or report.get("startTime")
    obs = "-".join(str(x) for x in (report.get("code", "nocode"), report.get("fightID", 0),
                                      r.get("name", "?"), server.get("name", "?")))
    cls = r.get("class") or q.get("class")
    spec = r.get("spec") or q.get("spec")
    return {
        "obs": obs,
        "date": _date(start) if start else "",
        "label": f"{cls}-{spec}",
        "class": cls,
        "spec": spec,
        "character": r.get("name", ""),
        "server": server.get("name", ""),
        "region": server.get("region", ""),
        "guild": (r.get("guild") or {}).get("name", ""),
        "report": report.get("code", ""),
        "fight": report.get("fightID", ""),
        "zone": q.get("zone", ""),
        "encounter": q.get("encounter", ""),
        "encounter_name": q.get("encounterName", ""),
        "difficulty": q.get("difficulty", ""),
        "metric": q.get("metric", ""),
        "amount": r.get("amount", ""),
        "duration": r.get("duration", ""),
        "ilvl": r.get("bracketData", ""),
    }


OBS_FIELDS = ["obs", "date", "label", "class", "spec", "character", "server", "region", "guild",
              "report", "fight", "zone", "encounter", "encounter_name", "difficulty", "metric",
              "amount", "duration", "ilvl"]


def convert(raw_dir, out_dir):
    files = sorted(f for f in os.listdir(raw_dir) if f.endswith(".json"))
    seen, names = set(), {}
    n_obs = n_rows = 0
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "items.csv"), "w", newline="", encoding="utf-8") as fi, \
         open(os.path.join(out_dir, "obs.csv"), "w", newline="", encoding="utf-8") as fo:
        wi = csv.writer(fi)
        wi.writerow(["obs", "item", "count", "part"])
        wo = csv.DictWriter(fo, fieldnames=OBS_FIELDS)
        wo.writeheader()
        for fn in files:
            with open(os.path.join(raw_dir, fn), encoding="utf-8") as f:
                page = json.load(f)
            q = page.get("_query", {})
            for r in page.get("rankings") or []:
                info = ranking_info(r, q)
                if info["obs"] in seen:
                    continue
                items = ranking_items(r)
                if not items:
                    continue
                seen.add(info["obs"])
                wo.writerow(info)
                n_obs += 1
                agg = {}
                for item, count, part, name in items:
                    agg[(item, part)] = agg.get((item, part), 0) + count
                    if name:
                        names.setdefault(item, name)
                for (item, part), count in agg.items():
                    wi.writerow([info["obs"], item, count, part])
                    n_rows += 1
    with open(os.path.join(out_dir, "item_names.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["item", "name"])
        for k in sorted(names):
            w.writerow([k, names[k]])
    return n_obs, n_rows


def cmd_convert(args):
    n_obs, n_rows = convert(os.path.join(args.out, "raw"), args.out)
    print(f"{n_obs} observations, {n_rows} item rows -> {args.out}/items.csv, obs.csv, item_names.csv")


# ---------------------------------------------------------------- main

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--env", help="file with WCL_CLIENT_ID=... and WCL_CLIENT_SECRET=... lines")
    p.add_argument("--min-points", type=int, default=200,
                   help="sleep until the hourly reset when fewer points than this are left")
    sub = p.add_subparsers(dest="cmd", required=True)

    z = sub.add_parser("zones", help="list expansions, zones, partitions and encounters")
    z.add_argument("--json", action="store_true")
    z.set_defaults(func=cmd_zones)

    pl = sub.add_parser("pull", help="pull character rankings with talents and gear")
    pl.add_argument("--zone", type=int, required=True)
    pl.add_argument("--difficulty", default="mythic", help="lfr, normal, heroic, mythic or an id")
    pl.add_argument("--partition", type=int, default=None, help="default: the zone's current one")
    pl.add_argument("--pages", type=int, default=5, help="pages of 100 rankings per encounter and spec")
    pl.add_argument("--metric", default=None, help="default: hps for healers, dps otherwise")
    pl.add_argument("--encounters", help="comma-separated encounter ids (default: all in the zone)")
    pl.add_argument("--specs", help="comma-separated class or class-spec slugs, e.g. mage,priest-shadow")
    pl.add_argument("--out", default="wcl-data")
    pl.set_defaults(func=cmd_pull)

    c = sub.add_parser("convert", help="turn raw JSON into items.csv and obs.csv")
    c.add_argument("--out", default="wcl-data")
    c.set_defaults(func=cmd_convert)

    d = sub.add_parser("discover", help="list raw reports for a zone and date range")
    d.add_argument("--zone", type=int, required=True)
    d.add_argument("--start", required=True, help="YYYY-MM-DD, e.g. the season start")
    d.add_argument("--end", default=dt.date.today().isoformat(), help="YYYY-MM-DD (default today)")
    d.add_argument("--pages", type=int, default=50, help="pages of 100 reports (per guild)")
    d.add_argument("--guilds", help="comma-separated guild ids: list only their reports")
    d.add_argument("--out", default="wcl-data")
    d.set_defaults(func=cmd_discover)

    fe = sub.add_parser("fetch", help="fetch fights, players and talents/gear of discovered reports")
    fe.add_argument("--top-guilds", type=int, default=None,
                    help="only reports of the N guilds with the most reports (follows the same players)")
    fe.add_argument("--min-reports", type=int, default=None,
                    help="only reports of guilds with at least this many reports")
    fe.add_argument("--difficulty", default=None, help="keep only this difficulty (default: all)")
    fe.add_argument("--out", default="wcl-data")
    fe.set_defaults(func=cmd_fetch)

    cr = sub.add_parser("convert-reports", help="turn fetched reports into items.csv and obs.csv")
    cr.add_argument("--unit", default="boss-day", choices=["fight", "boss-day", "day", "week"],
                    help="one observation per character and: pull, boss and day (default), day or week; "
                         "the latest pull in each is kept")
    cr.add_argument("--out", default="wcl-data")
    cr.set_defaults(func=cmd_convert_reports)

    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
