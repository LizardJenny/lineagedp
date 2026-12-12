# Warcraft Logs builds for lineagedp

Pulls World of Warcraft builds (talents, gear, enchants, gems) from the
[Warcraft Logs v2 API](https://www.warcraftlogs.com/v2-api-docs/warcraft/) and writes them in
lineagedp's long format, so build switching can be fitted like decklists.

## Mapping

| lineagedp   | Warcraft Logs                                                     |
|-------------|-------------------------------------------------------------------|
| `obs`       | one player on one ranked fight (`report-fight-character-server`)  |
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

Python 3.8 or later, standard library only.

```sh
python tools/wcl/wcl.py zones                        # find the current raid's zone id
python tools/wcl/wcl.py pull --zone <id> --pages 5   # every boss x spec, top 500 parses each, Mythic
python tools/wcl/wcl.py convert                      # wcl-data/items.csv, obs.csv, item_names.csv
python -m unittest discover tools/wcl/tests          # tests, no network
```

`pull` saves each API answer under `wcl-data/raw/` and skips what it already has, so re-running it
resumes. It checks the hourly points budget every 20 calls and sleeps until the reset when fewer than
`--min-points` are left. Use `--specs mage,priest-shadow` or `--encounters` for a small test first.

Then in R:

```r
source("tools/wcl/load.R")
wcl <- wcl_read("wcl-data", spec = "Mage-Frost")
fit <- lineage_fit(wcl$data, date = wcl$date, label = wcl$label,
                   item_weights = wcl$item_weights, part_weights = wcl$part_weights)
```

## Caveats

- Rankings are each character's best parse per boss, among top players only, much like tournament
  decklists. Dates are when that best parse happened, so a character appears once per boss.
- The shape of the rankings JSON is not documented. `convert` reads both the flat `talents`/`gear`
  shape and the `combatantInfo.talentTree` shape. Check the first raw file after a test pull.
- Following individual players across weeks, and Mythic+, need report-level pulls; not done yet.
