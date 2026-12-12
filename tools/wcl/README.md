# Warcraft Logs builds for lineagedp

Pulls World of Warcraft builds (talents, gear, enchants, gems) from the
[Warcraft Logs v2 API](https://www.warcraftlogs.com/v2-api-docs/warcraft/) and writes them in
lineagedp's long format, so build switching can be fitted like decklists.

## Mapping

| lineagedp   | Warcraft Logs                                                     |
|-------------|-------------------------------------------------------------------|
| `obs`       | one character on one boss pull (`report-fight-character`)        |
| `date`      | the fight's date (UTC)                                            |
| `item`      | `talent:<id>`, `item:<id>`, `enchant:<id>`, `gem:<id>`            |
| `count`     | talent points/rank; 1 per gear piece, enchant or gem copy         |
| `part`      | `talents`, `gear`, `enchants`, `gems`                             |
| `label`     | `Class-Spec`                                                      |

Patch and season dates make natural `flux_dates`.

## Credentials

Create a client at <https://www.warcraftlogs.com/api/clients/> and set `WCL_CLIENT_ID` and
`WCL_CLIENT_SECRET` in your environment, or put them in a `.env` file and pass `--env .env`.
`.env` and `wcl-data/` are in `.gitignore`. Never commit the secret.

## Running

Python 3.8 or later, standard library only. Find the zone first:

```sh
python tools/wcl/wcl.py zones          # zone and encounter ids of every expansion
```

### Raw reports (main route)

Raw reports cover everyone who uploads, not only top players, and the same characters show up
week after week, so individual build switches can be followed.

```sh
# 1. List the zone's reports since the season started (one cheap query per 100 reports).
python tools/wcl/wcl.py discover --zone <id> --start 2026-09-01 --pages 50
# 2. Fetch each report's boss pulls, players and their CombatantInfo (talents, gear).
#    --top-guilds keeps the guilds that logged most often, which follows the same raiders.
python tools/wcl/wcl.py fetch --top-guilds 300 --difficulty mythic
# 3. One observation per character, boss and day (latest pull kept); or --unit fight|day|week.
python tools/wcl/wcl.py convert-reports --unit boss-day
```

`discover --guilds 123,456` lists all reports of chosen guilds instead. `obs.csv` has a `character`
column (`name-server-region`) for following one player across observations.

### Rankings (top parses only)

```sh
python tools/wcl/wcl.py pull --zone <id> --pages 5   # every boss x spec, top 500 parses each, Mythic
python tools/wcl/wcl.py convert
```

### Both

Every command saves each API answer under `wcl-data/` and skips what it already has, so re-running
resumes. It checks the hourly points budget every 20 calls and sleeps until the reset when fewer than
`--min-points` are left. Run a small test first (`discover --pages 1`, or `pull --specs mage`).

```sh
python -m unittest discover tools/wcl/tests          # tests, no network
```

Then in R:

```r
source("tools/wcl/load.R")
wcl <- wcl_read("wcl-data", spec = "Mage-Frost")
fit <- lineage_fit(wcl$data, date = wcl$date, label = wcl$label,
                   item_weights = wcl$item_weights, part_weights = wcl$part_weights)
```

## Caveats

- Reports only cover players whose raid uploads logs, and private reports are not listed.
- Spec labels come from Blizzard spec ids; an id not in `SPECS` (a new spec) is labelled with the
  class and the bare id.
- Rankings are each character's best parse per boss, among top players only, much like tournament
  decklists. Dates are when that best parse happened.
- The JSON shapes of rankings and CombatantInfo events are not fully documented. The converter reads
  both the flat `talents`/`gear` shape and the `talentTree` shape. Check the first files of a test pull.
- Mythic+ is not covered yet.
