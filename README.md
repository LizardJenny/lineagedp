# lineagedp

Track lineages through time in dated, itemised data.

You have observations with dates, and each observation is a set of counted items: decklists and their
cards, bills and the provisions they contain, malware samples and their features, software projects and
their dependencies. lineagedp groups the observations into clusters and follows each cluster from week to
week. A cluster followed through time is a *lineage*. Lineages can drift, split off from one another,
appear, and die out, and the model tracks all of that directly, with no separate step to link one week's
clusters to the next.

The model is a temporal Dirichlet process mixture, fitted by Gibbs sampling, with the sampler in C++. It
is the model from the accompanying paper on trading card game metagames, and gives exactly the paper's
results for the same data and seed.

## Installing

```r
# install.packages("remotes")
remotes::install_github("LizardJenny/lineagedp")
```

## A first fit

```r
library(lineagedp)

# Half a year of made-up weekly observations with known lineages and a shake-up in week 14.
sim <- simulate_lineages(weeks = 26, flux_week = 14)

fit <- lineage_fit(
  sim$data,
  date = sim$info$date,
  label = sim$info$label,
  item_weights = sim$item_weights,
  part_weights = sim$part_weights,
  flux_dates = sim$flux_date
)

fit                                                # short summary
lineages(fit)                                      # one row per lineage
plot(fit)                                          # each lineage's share over time
adjusted_rand(fit$obs$lineage, sim$info$lineage)   # agreement with the truth
```

The vignette, `vignette("lineagedp")`, walks through this example in more detail.

## Your data

`lineage_fit()` takes a long data frame with one row per item of each observation:

| column  | what it holds                                                 |
|---------|---------------------------------------------------------------|
| `obs`   | the observation's id                                          |
| `item`  | the item                                                      |
| `count` | how many copies of the item the observation has               |
| `part`  | optional: which part of the observation the item is in        |

and, separately, a `date` for each observation and optionally a `label`.

**Parts** keep groups of items apart: the same item in two parts counts as two different items. A
decklist has a main deck and a sideboard; a software project has runtime and development dependencies.
Leave the column out if your data has no such split.

**Labels** are external names that are right most of the time: the community name of a deck, the family
name an antivirus vendor gives a sample. The model treats a label as a second, noisy observation of the
cluster, and uses it to decide where to start the sampler each week. Labels are optional.

## Setting it up for a domain

The model itself knows nothing about card games or anything else. What it needs from you:

- **`item_weights`**, a named vector. Items found in almost every observation, whatever its lineage, add
  a lot of counts but say little about which lineage an observation belongs to. Give them a weight below 1.
  A weight of 0 drops an item.
- **`part_weights`**, a named vector, to count one part less (or more) than another.
- **`flux_dates`**, dates when you expect many lineages to change at once. The carried prior is weaker for
  three weeks after each (`flux_days`), so lineages can follow the change rather than be cut in two.

Anything you don't name gets weight 1.

| domain       | observation   | items                     | parts                | flux dates                      |
|--------------|---------------|---------------------------|----------------------|---------------------------------|
| card game    | decklist      | cards (lands at 0.3)      | main, side (0.55)    | set releases, bans              |
| legislation  | bill          | provisions or acts cited  |                      | new parliament, major rulings   |
| malware      | sample        | imports, strings, packers |                      | toolkit releases                |
| software     | project       | dependencies              | runtime, dev         | major framework releases        |

The card-game settings from the paper, for decklists in a data frame `decks` with `part` set to `"main"`
or `"side"` and a character vector `lands`:

```r
fit <- lineage_fit(
  decks, date, label = deck_names,
  item_weights = setNames(rep(0.3, length(lands)), lands),
  part_weights = c(side = 0.55)
)
```

## How the model works

Time is cut into slices, a week by default. Within a slice, observations are clustered by a Dirichlet
process mixture: each cluster has an item mix with a Dirichlet prior, and a new observation joins an
existing cluster with probability proportional to the cluster's size times how well its items fit, or
starts a new one with probability proportional to `alpha`.

What ties the slices together is the prior each cluster brings into the next slice:

- its **item counts** from earlier slices, decayed with a half-life of `half_life` days and then rescaled
  to a fixed total of `carry` weighted copies;
- its **size**, decayed the same way, which is its weight in the Chinese restaurant process. A cluster
  whose decayed size drops below `min_mass` is closed and cannot come back.

Rescaling the carried counts to a fixed total is the main design choice. A lineage's prior is then
equally firm whether it has 5 observations behind it or 500, so a big lineage does not swallow its
neighbours and a small one is not forgotten after one quiet week.

## Choosing settings

| argument      | default | what it controls                                                          |
|---------------|---------|---------------------------------------------------------------------------|
| `carry`       | 500     | how firmly a lineage holds on to its item mix from week to week           |
| `flux_carry`  | 300     | the same, for `flux_days` (21) after each flux date                       |
| `half_life`   | 7       | days for a lineage's carried size to halve                                |
| `slice_days`  | 7       | length of a slice                                                         |
| `alpha`       | 3       | how readily new lineages open                                             |
| `beta`        | 0.03    | smoothing of item mixes                                                   |
| `label_weight`| 1       | how much a label counts as evidence (0: only used to start the sampler)   |
| `min_label`   | 5       | labels seen fewer times than this are ignored                             |
| `sweeps`      | 30      | Gibbs sweeps per slice                                                    |

With no ground truth to score against, use held-out prediction. `holdout` leaves some observations out
and scores each by its log predictive probability, both before its slice is fitted (`ahead`, a
forecast) and after (`within`). Compare these across settings: a carry that is too weak forgets what
each lineage holds, and one that is too strong can't follow a lineage that changes. `lineage_seeds()`
refits with several seeds and reports how well they agree.

## Reproducibility

The sampler is a literal port of the JavaScript that produced the paper's results (not public): same
random number generator, same `lgamma`, same order of summation. The
same data and seed give the same lineages, and held-out scores that agree to 1e-9. The tests check this
against fits made by the JavaScript (`tests/testthat/golden`, made by `tools/make-golden.mjs`). The JavaScript options
`rho` and `baseStrength`, which the paper doesn't use, are not ported.

A year of about 14,000 decklists fits in about 4 seconds on one core.

The package and its tests contain no real decklists, community names or player ids.

## Licence

MIT. See `LICENSE.md`.
