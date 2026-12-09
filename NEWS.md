# lineagedp 0.3.0

* Builds are now called variants, a domain-neutral name: `lineage_builds()` is `lineage_variants()`,
  `promote_builds()` is `promote_variants()`, and the `build` column and `builds` table are `variant` and
  `variants`. Results are unchanged.

# lineagedp 0.2.0

* Variants (called builds in this release, as `lineage_builds()` and `promote_builds()`): a second
  Dirichlet process inside each lineage, pooled over time, matching the paper's JavaScript exactly for the
  same seed; and promotion of a variant to a lineage of its own when it and its lineage's biggest variant
  each have enough signature items (items that count in full: item and part weight 1).

# lineagedp 0.1.0

* First version: `lineage_fit()` (temporal DP with flux carry, label-guided placement and held-out predictive),
  summaries, `simulate_lineages()`, and tests against the JavaScript model of the paper.
* Domain-neutral names (the package was first written as `decklineage`): observations (`obs`) of counted items
  (`item`, `count`) in optional parts (`part`), with external `label`s. The card-game setup is no longer built in:
  lands and the sideboard are now `item_weights` and `part_weights`, given by the user. With
  `item_weights = setNames(rep(0.3, length(lands)), lands)` and `part_weights = c(side = 0.55)` the fits are
  identical to `decklineage`'s.
