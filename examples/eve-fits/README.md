# EVE Online ship fittings as lineagedp observations

A ship fitting in EVE Online is a decklist in everything but name. Each lost ship
is published as a killmail that lists every module fitted to it, slot by slot,
with a timestamp. So each fit is a dated observation made of counted items, in
parts (high, mid and low slots, rigs, drone bay), which is exactly what
`lineage_fit()` takes. Lineages are fit archetypes ("doctrines" in EVE terms)
followed week to week: they drift as players swap modules, split, appear when a
new fit catches on and die out when it falls out of use.

No game account is needed. Killmails are public, and EVE Ref republishes every
day of them as a bulk archive.

## Steps

```sh
# 1. Victim fittings for a date range (about 10,000 fits and 2.5 MB of download a day).
python3 pull_fits.py 2026-06-15 2026-12-13 data/eve_fits

# 2. Module names and space classes, from the EVE Ref reference data.
curl -O https://data.everef.net/reference-data/reference-data-latest.tar.xz
python3 build_reference.py reference-data-latest.tar.xz data

# 3. One hull in lineagedp's long format (621 is the Caracal).
python3 prep.py data 621 caracal

# 4. Fit and describe the biggest lineages. Add "tune" to tune on held-out weeks first.
Rscript fit_hull.R caracal
```

`prep.py` drops loaded charges (ammunition, scripts), so a fit is what is fitted
rather than what happened to be loaded, and it drops cargo.

## The mapping

| lineagedp            | EVE                                                      |
|----------------------|----------------------------------------------------------|
| observation          | one lost ship's fitting (a killmail victim)               |
| `item`, `count`      | module name and how many are fitted                       |
| `part`               | slot rack: `high`, `mid`, `low`, `rig`, `drone`            |
| `date`               | killmail time                                             |
| lineage              | a fit archetype, followed week to week                    |
| `flux_dates`         | balance patches and expansions                            |
| `lineage_outcomes()` | where the fit dies (highsec, lowsec, nullsec, wormhole), how many attackers |

## What a first pass found (Jun 15 to Dec 13 2026)

Settings came from `lineage_tune()` on Ishtar fits (alpha 0.54, beta 0.13,
carry 1200), with `flux_detect = 0.1`.

- **Catalyst** (44k fits): the lineages separate highsec suicide-gank fits by
  budget (a tech II blaster fit, a cheap "civilian afterburner" fit, a tech I
  sensor-booster fit), each 92 to 100% in highsec, from a nullsec armour brawler.
  The cheap gank lineage jumps from about 10% to 35% of losses in single weeks,
  which looks like organised gank campaigns, and the tech I sensor-booster
  lineage falls from 25% of losses in August to zero by late November.
- **Caracal** (22k fits): a rapid light missile fleet fit (the biggest lineage,
  steady at about 20%), a heavy assault missile brawler, a heavy missile kiter,
  and two lowsec Faction Warfare fits that differ only in which launcher they
  use. The 'Arbalest' launcher version falls from about 10% of losses in June to
  zero by October while the SV-2000 version carries on: a module replacement
  inside one archetype, which `lineage_variants()` or `merge = TRUE` should
  treat as one lineage.
- **Ishtar** (42k fits): almost all nullsec ratting fits, split by drone type,
  which in practice is the damage type of the local NPC faction. Stable all half
  year, so a weak showcase for lineage dynamics.

## Attacking gangs: ships in use

Killmails also list every attacker: ship, the weapon that hit, corporation and
alliance. Attackers survived, so this side is a rough record of ships in use, at
least in PvP. It has no fits, so here each observation is one kill's attacking
gang: attacker hulls (part `ship`) and weapons (part `weapon`, weighted 0.5),
with counts, labelled by the alliance most attackers belong to.

```sh
python3 pull_attackers.py 2026-06-15 2026-12-13 data/eve      # about 14M attacker rows
python3 prep_gangs.py data fleets 10                           # kills with 10+ player attackers
Rscript fit_gangs.R fleets names.csv                           # names.csv: alliance id,name (optional)
```

First pass on 278k kills with 10 or more attackers (about 10 minutes, settings
carried over from the Ishtar tuning): 301 lineages, and the big ones read as
fleet doctrines with their owners, but the biggest lineage was only about 2% of
kills and flux was flagged in 25 of 26 weeks.

`tune_gangs.R` tunes on a sample of 1,500 kills a week (39k kills, about 5
minutes on 4 cores), and `fit_gangs.R fleets names.csv fleets_tune.rds` refits
everything with the result (alpha 0.22, beta 0.011, carry 1400, half-life 14
days; about 24 minutes, 1,056 lineages). Beta was at the bottom of its range, so
a wider range may go lower still. The tuned lineages are tighter doctrines with
clearer owners than the first pass:

| Lineage | Kills | Median gang | Main alliance | Signature hulls |
|---|---|---|---|---|
| Omen Navy Issue gang with Hyena, Stork, Bifrost | 4,642 | 21 | The Initiative. 70% | Omen Navy Issue, Hyena, Stork, Bifrost, Keres |
| Typhoon battleship fleet | 2,370 | 38 | Brotherhood of Spacers 78% | Typhoon Fleet Issue, Typhoon, Damnation, Apocalypse Navy Issue |
| Zealot and Deimos fleet | 2,279 | 56 | The Initiative. 65% | Zealot, Deimos, Damnation, Monitor, Eos |
| Marauder gang | 1,962 | 14 | 7.62 69% | Paladin, Kronos, Golem, Succubus |
| Raven fleet | 2,006 | 81 | Fraternity. 73% | Raven, Vulture, Hyena, Huginn, Raven Navy Issue |
| Navy cruiser gang | 3,487 | 13 | Minmatar Fleet Alliance 51% | Exequror Navy Issue, Stabber Fleet Issue, Omen Navy Issue |
| Black ops drop | 2,247 | 16 | The Initiative. 49% | Redeemer, Widow, Panther, Sin |

### Flux in every week

Flux stays on in 25 of 26 weeks after tuning, and `flux_temper` down to 0.001
does not change that. The switch prefers the weaker carry whatever the carry
is: on the sample it fires in 25 weeks at carry 1400 (flux carry 1000), 25 at
300 (100), 24 at 150 (50) and 12 at 100 (30). Gang compositions move week to week
with who is online, so a strongly carried mix never fits. For this data, leave
`flux_detect` off and read sudden changes from the lineages instead, or lower
`carry` to about 100. A fit where flux fires in nearly every slice is a sign
the carry is too strong, which the package could warn about.

## Caveats

- Only lost ships are seen, so lineage shares are shares of losses, not of use.
  Fits that die more often are over-represented.
- `flux_detect` turned on in the first 2 to 4 weeks of most hulls (and in most
  weeks for the Raven, whose losses mix many unrelated PvE fits). That is more
  likely the model settling in from an empty start than a real meta change; a
  burn-in period, or checking against the patch calendar, would tell.
- There is no community name for a fit, so `label` is unused. The victim's
  alliance is a candidate label, since fleet doctrines are set by alliances.
