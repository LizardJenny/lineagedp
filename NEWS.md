# lineagedp 0.1.0

* First version: `lineage_fit()` (temporal DP with flux carry, label-guided placement and held-out predictive),
  summaries, `simulate_lineages()`, and tests against the JavaScript model of the paper.
* Domain-neutral names (the package was first written as `decklineage`): observations (`obs`) of counted items
  (`item`, `count`) in optional parts (`part`), with external `label`s. The card-game setup is no longer built in:
  lands and the sideboard are now `item_weights` and `part_weights`, given by the user. With
  `item_weights = setNames(rep(0.3, length(lands)), lands)` and `part_weights = c(side = 0.55)` the fits are
  identical to `decklineage`'s.
