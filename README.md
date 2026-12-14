# lineagedp

Track lineages through time in dated, itemised data.

You have observations with dates, and each observation is a set of counted items: decklists and their
cards, survey respondents and the issues they name or take a position on, malware samples and their
features, software projects and their dependencies. lineagedp groups the observations into clusters
and follows each cluster from week to week. A cluster followed through time is a *lineage*. Lineages
can drift, split off from one another, appear, and die out, and the model tracks all of that
directly, with no separate step to link one week's clusters to the next.

The model is a temporal Dirichlet process mixture, fitted by Gibbs sampling, with the sampler in C++. It
is the model from the accompanying paper on trading card game metagames, with one change by default:
each week is smoothed over only the items and labels seen so far (see [Adding new data](#adding-new-data)).
`smoothing = "all"` gives the paper's model exactly.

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
- **`flux_dates`**, dates when you expect many lineages to change at once. For `flux_days` days after each
  (21 by default; set it to suit your domain) the carried prior is weaker (`flux_carry` instead of
  `carry`), so lineages can follow the change rather than be cut in two.

Anything you don't name gets weight 1.

| domain       | observation   | items                     | parts                | flux dates                      |
|--------------|---------------|---------------------------|----------------------|---------------------------------|
| card game    | decklist      | cards (lands at 0.3)      | main, side (0.55)    | set releases, bans              |
| surveys      | respondent    | issues taken a stance on  |                      | elections, major events         |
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

## Adding new data

When the next week of decklists or a new survey wave comes in, `lineage_update()` carries a fit on from
its last slice instead of refitting everything. Each fit keeps the state its sampler ended in, so the
update starts exactly where the fit stopped, with the same settings. The earlier observations keep their
lineages, and new lineages are numbered on from the fit's.

```r
fit <- lineage_fit(decks, date, label = deck_names, item_weights = land_weights)
saveRDS(fit, "fit.rds")

# A week later:
fit <- readRDS("fit.rds")
fit <- lineage_update(fit, new_decks, new_date, label = new_names)
```

The result is bit for bit the fit of all the observations at once, new cards and new deck names
included. That works because of how the model smooths each lineage's item and label mix: by default
(`smoothing = "forward"`) a week counts only the items and labels seen up to that week, so nothing in a
week depends on later data. The paper's model (`smoothing = "all"`) smooths every week over all the data's
items and labels, so a card first played in March changes January a little; its fits can't be continued.
The two agree whenever every item and label is already in the first week. New observations must be dated
after the fit's last slice.

To place new observations in the existing lineages without fitting them, use `predict(fit, new_decks,
new_date)`. It gives each observation's most probable lineage and the chance that it starts a new one.

## Variants

A lineage often holds a few *variants*: versions that share its core but differ in a handful of items. Two
decks on the same shell with different finishers, or a malware family with two payloads.
`lineage_variants()` finds them by fitting the same temporal model inside each lineage, one level down.
Each variant carries its item mix forward slice by slice, so a lineage that only drifts stays one variant,
while two versions in use side by side come apart. A new variant's prior is the lineage's own item mix of
the slice before, so only the items that set it apart count as evidence for it. Split-merge moves let a
variant that many observations switch to at once open in one step. Observations never move to another
lineage.

```r
v <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights)
v$variants          # one row per lineage and variant
head(v$obs)         # the variant of each observation (1 = the lineage's biggest)
```

`method = "pooled"` gives the earlier pass, which pools each lineage's observations over time with the
lineage's item mix as every variant's prior. It ignores time, so it tends to cut a drifting lineage into
eras.

Two lineages that share a large core can end up as one lineage however the temporal model is tuned,
because the shared items outweigh the few that differ. `promote_variants()` gives such a variant a lineage of
its own when it and the lineage's biggest variant each have enough *signature items*: items in most of one
variant's observations and few of the other's. Only items that count in full (item weight and part weight
both 1) can be signature items, so in a card game lands and sideboard cards don't count. Variants that
differ only in how many copies they hold are never promoted.

```r
p <- promote_variants(fit, sim$data, sim$item_weights, sim$part_weights)
p$offshoots       # the promoted variants, their parents and their signature items
p$obs             # lineages after promotion
```

Given a fit, `promote_variants()` runs the pooled variants pass first, as the paper's JavaScript does (its
settings were chosen with that pass). You can also pass it variants from `lineage_variants()`.

Pass both functions the same weights as the fit. Their results match the paper's JavaScript exactly for
the same seed.

## Trees of lineages

`lineage_ncrp()` lets the data decide how deep the lineages go: a lineage can have sublineages, and those
their own, as in a virus's named lineages (BA.2 > BA.2.12 > BA.2.12.1). Each node of the tree is a lineage
as above, with a carried item mix and a half-life. A new sublineage starts from its parent's mix, so it pays
only for the items it adds. Names can be paths, with one name term per level.

```r
sim <- simulate_tree(weeks = 30)
tree <- lineage_ncrp(sim$data, setNames(sim$info$date, sim$info$obs), split_merge = 10)
tree                                  # nodes by depth
head(tree$obs)                        # each observation's node and path ("2.6.14")
top <- ncrp_cut(tree, 1)              # the partition at depth 1, as a flat fit
```

## Choosing settings

The settings below are arguments of `lineage_fit()`, then of `lineage_variants()` and `promote_variants()`.
The defaults are the paper's, tuned on weekly card-game data; the last column says when you might change
one.

**Domain setup** (no defaults to speak of: these describe your data)

| argument       | default | what it does                                                   | change it when                                                        |
|----------------|---------|----------------------------------------------------------------|-----------------------------------------------------------------------|
| `item_weights` | `NULL`  | named vector; copies of each named item count this much        | some items are in almost every observation, whatever its lineage      |
| `part_weights` | `NULL`  | named vector; copies in each named part count this much        | one part (a sideboard, dev dependencies) says less about the lineage  |
| `flux_dates`   | `NULL`  | dates of sudden change; the carry is weaker after each         | you know when many lineages changed at once                           |
| `holdout`      | `NULL`  | logical, per observation; leave these out and score them       | tuning the settings below                                             |

**Model settings**

| argument       | default | what it does                                                   | change it when                                                        |
|----------------|---------|----------------------------------------------------------------|-----------------------------------------------------------------------|
| `slice_days`   | 7       | length of a slice, in days                                     | your data is much sparser (longer) or denser (shorter) than weekly    |
| `half_life`    | 7       | days for a lineage's carried size to halve                     | lineages should survive longer gaps (raise) or fade faster (lower)    |
| `carry`        | 500     | strength of the carried item mix, in weighted copies           | lineages are cut in two (lower) or merge with neighbours (raise)      |
| `flux_carry`   | 300     | the carry during a flux window                                 | lineages still break at flux dates (lower)                            |
| `flux_days`    | 21      | length of the flux window after each of `flux_dates`, in days  | the change after a flux date takes shorter or longer to settle        |
| `alpha`        | 3       | prior weight of a new lineage in each slice                    | too many tiny lineages (lower) or new ones are missed (raise)         |
| `beta`         | 0.03    | smoothing of each lineage's item mix                           | rarely                                                                |
| `min_mass`     | 0.05    | a lineage whose decayed size falls below this is closed        | rarely; lower it to let lineages come back after long gaps            |
| `smoothing`    | `"forward"` | smoothing over the items and labels seen so far; `"all"`: over all the data's | you need the paper's model exactly (`"all"`); such fits can't be updated |

**Labels** (only matter when you pass `label`)

| argument       | default | what it does                                                   | change it when                                                        |
|----------------|---------|----------------------------------------------------------------|-----------------------------------------------------------------------|
| `label_weight` | 1       | how much a label counts as evidence (0: only seeds the sampler)| labels are noisier (lower) or more reliable (raise) than items        |
| `label_beta`   | 0.5     | smoothing of each lineage's label mix                          | rarely                                                                |
| `min_label`    | 5       | labels seen fewer times than this are ignored                  | your data is small (lower) or full of one-off names (raise)           |

**Sampler**

| argument       | default | what it does                                                   | change it when                                                        |
|----------------|---------|----------------------------------------------------------------|-----------------------------------------------------------------------|
| `sweeps`       | 30      | Gibbs sweeps per slice                                         | seeds disagree (raise)                                                |
| `seed`         | 1       | seed of the sampler; same data and seed, same fit              | checking stability with `lineage_seeds()`                             |
| `split_merge`  | 0       | split-merge proposals after each sweep (0: plain Gibbs)        | checking the fit: the paper's check uses 20                           |
| `split_guard`  | `TRUE`  | a split is kept only if both parts pass the signature test     | `NULL` lets split-merge cut a lineage's builds into lineages          |

**Variants** (`lineage_variants()`). Some settings apply to one method only; `carry` and `evidence` have a
default for each.

| argument       | default            | what it does                                                        | change it when                                                            |
|----------------|--------------------|---------------------------------------------------------------------|---------------------------------------------------------------------------|
| `method`       | `"temporal"`       | `"temporal"`: fit over time, one level down; `"pooled"`: the earlier pass, pooled over time | you need results comparable with the pooled pass                          |
| `date`         | from the fit       | date of each observation (temporal only)                            | `fit` is a data frame without a `date` column                             |
| `min_n`        | 40                 | only lineages with at least this many observations are split        | you want variants of smaller lineages (lower)                             |
| `alpha`        | 0.5                | how readily a new variant opens                                     | too many variants (lower) or distinct variants are missed (raise)         |
| `carry`        | 500 / 50           | temporal: strength of a variant's carried item mix; pooled: strength of the lineage's item mix as each variant's prior | temporal: as for `lineage_fit()`; pooled: variants stray too far (raise) or can't separate (lower) |
| `evidence`     | 0.35 / 0.25        | every weighted copy counts this much (copies aren't independent)    | lineages split into too many variants (lower)                             |
| `base`         | 50                 | temporal: strength of the lineage's previous-slice mix as a new variant's prior | new variants open on noise (raise) or are missed (lower)                  |
| `split_merge`  | 5                  | temporal: split-merge proposals after each sweep (0: none)          | variants that many observations switch to at once are missed (raise)     |
| `split_near`   | 0.9                | temporal: share of those proposals that pair near neighbours        | rarely                                                                    |
| `split_scans`  | 2                  | temporal: restricted Gibbs scans that set up each proposal          | rarely                                                                    |
| `stop_after`   | 3                  | temporal: a slice stops once nothing moved for this many sweeps     | variants look unsettled (0 runs every sweep)                              |
| `slice_days`   | 7                  | temporal: length of a slice, in days                                | as for `lineage_fit()`                                                    |
| `half_life`    | 7                  | temporal: days for a variant's carried size to halve                | as for `lineage_fit()`                                                    |
| `beta`         | 0.03               | temporal: smoothing of each variant's item mix                      | rarely                                                                    |
| `min_mass`     | 0.05               | temporal: a variant whose decayed size falls below this is closed   | rarely                                                                    |
| `init`         | 4                  | pooled: variants the sampler starts from                            | rarely                                                                    |
| `min_size`     | 5                  | variants smaller than this are folded into the biggest              | small variants are noise in your data (raise)                             |
| `sweeps`       | 30                 | Gibbs sweeps (per slice, or per lineage for the pooled pass)        | seeds disagree (raise)                                                    |
| `seed`         | 1                  | seed of the variants sampler                                        | checking stability                                                        |

**Promotion** (`promote_variants()`)

| argument       | default | what it does                                                   | change it when                                                        |
|----------------|---------|----------------------------------------------------------------|-----------------------------------------------------------------------|
| `min_n`        | 100     | a variant needs this many observations to be promoted            | your data is small (lower)                                            |
| `signature`    | 5       | signature items each side needs                                | promotions vary by seed (raise) or real splits are missed (lower)     |
| `hi`           | 0.75    | share of one variant an item must reach to be a signature item   | rarely                                                                |
| `lo`           | 0.15    | share of the other variant it must stay under                    | rarely                                                                |
| `seed`         | 1       | seed of the pooled variants pass, when given a fit               | checking stability                                                    |

With no ground truth to score against, use held-out prediction. `holdout` leaves some observations out
and scores each by its log predictive probability, both before its slice is fitted (`ahead`, a
forecast) and after (`within`). Compare these across settings: a carry that is too weak forgets what
each lineage holds, and one that is too strong can't follow a lineage that changes. `lineage_seeds()`
refits with several seeds and reports how well they agree.

`lineage_tune()` does this search for you, on any data. It fits many configurations (a random joint
search by default, or a grid), scores each by held-out prediction and by agreement between seeds, and
recommends one; `summary()` shows which settings move the scores at all, and `plot()` draws them. It can
also score against reference labels you trust (`truth`) or a scoring function of your own, tune the
variants pass (`model = "variants"`), and run its fits in parallel (`cores`, or a `future` plan):

```r
tuned <- lineage_tune(data, date = info$date, label = info$label,
                      item_weights = c(lodash = 0.3), part_weights = c(dev = 0.5),
                      n = 40, cores = 4)
summary(tuned)
fit <- do.call(lineage_fit, c(list(data, info$date, info$label), tuned$recommended))
```

## Baselines

`lineage_baseline()` fits three simpler models with the same sampler, for comparison: the plain
recurrent CRP (`method = "rcrp"`: carried counts decay with the half-life, with no fixed-strength carried
mix; with `label` it is the RCRP with names, and `group_start` switches the name-grouped start), one static
mixture over all the data (`"static"`), and a mixture fitted to each slice on its own with its clusters
linked slice to slice by Hungarian matching on the Hellinger distance between their item mixes
(`"weekly"`). The result is a `lineage_fit`, so every summary works on it. Each is tuned the same way as the
main model, one method at a time:

```r
tuned <- lineage_tune(data, date = info$date, model = "baseline", method = "weekly", n = 20)
weekly <- do.call(lineage_baseline, c(list(data, info$date), tuned$recommended))
```

## Licence

MIT. See `LICENSE.md`.
