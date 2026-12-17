# World of Warcraft endgame zone mixes as lineagedp observations

Uses the WoW Avatar History dataset (Lee, Chen, Cheng and Lei, MMSys 2011): 10-minute
snapshots of every online character on one Taiwanese Horde realm, 2006 to 2009.

Each observation is one character's week at the level cap (60, then 70 from The
Burning Crusade, then 80 from Wrath of the Lich King), and its items are the zones
the character was seen in that week, counted once each. Lineages are endgame
routines (raiding, farming, levelling alts in the old world, and so on) followed
week to week. The point of this example is that the patch calendar is known, so
`flux_detect` can be checked against real dates of sudden change.

```sh
python3 prep.py wowah_observations.parquet wz 250   # 250 player-weeks per week
Rscript fit_zones.R wz
```

Count zones once per week, not by snapshot. With snapshot counts (often hundreds
in one city), every player-week became its own lineage (10,138 lineages from
36,448 observations).

## First pass (250 player-weeks a week, untuned settings, one seed)

- The two pre-expansion lineages (Molten Core and Blackrock raiding; the
  Plaguelands and Undercity) both die in the week of 2007-01-15, the week The
  Burning Crusade came out.
- A Northrend lineage (Dalaran, Dragonblight, Storm Peaks, Icecrown) is born
  2008-11-17, the week after Wrath of the Lich King came out.
- Flux is flagged in the weeks of The Burning Crusade (2007-01-15), patch 2.4
  (2008-03-24 and 03-31), patch 3.0.2 (2008-10-06 to 10-20) and Wrath of the Lich
  King (2008-11-10).
- It is also flagged in about nine other weeks, two of them weeks with gaps in
  the snapshots (88 and 123 observations instead of 250). Tuning and a run on
  all player-weeks would show how many of those are real.

The patch dates are the US release dates; the Taiwanese realm may differ by a
few days.
