# lineagedp

Track lineages through time in dated, itemised data.

You have observations with dates, and each observation is a set of counted
items: decklists and their cards, survey respondents and the issues they name or
take a position on, malware samples and their features, software projects and
their dependencies. lineagedp groups the observations into clusters and follows
each cluster from week to week. A cluster followed through time is a *lineage*.
Lineages can drift, split off from one another, appear and die out, and the
model tracks all of that directly, with no separate step to link one week's
clusters to the next.

The model is a temporal Dirichlet process mixture (a recurrent Chinese
restaurant process whose carried item mix has a fixed strength), fitted slice by
slice by Gibbs sampling, with the sampler in C++. Around it the package has:

- tools to look at a fit: summaries, lineage events, signature items, item
  drift, outcomes by lineage and nine views of a fit to plot;
- `lineage_update()` and `predict()` for data that keeps coming;
- variants (builds) inside each lineage, and trees of lineages of unknown depth;
- tuning on held-out data, seed agreement or reference labels, in parallel;
- baselines fitted with the same sampler, for comparison;
- simulators with known truth.

## Contents

- [Installing](#installing)
- [A first fit](#a-first-fit)
- [Your data](#your-data)
- [Setting it up for a domain](#setting-it-up-for-a-domain)
- [How the model works](#how-the-model-works)
- [Looking at a fit](#looking-at-a-fit)
- [Adding new data](#adding-new-data)
- [Variants](#variants)
- [Trees of lineages](#trees-of-lineages)
- [Choosing settings](#choosing-settings)
- [Baselines](#baselines)
- [Speed](#speed)
- [Function index](#function-index)
- [The paper](#the-paper)
- [Development](#development)
- [Licence](#licence)

## Installing

lineagedp has C++ code, so installing it from GitHub needs a compiler: Rtools on
Windows, the Xcode command line tools on macOS (`xcode-select --install`), and
`build-essential` (or your distribution's equivalent) on Linux.

```r
# install.packages("remotes")
remotes::install_github("LizardJenny/lineagedp")
```

The package needs R and Rcpp. ggplot2 (for `autoplot()`), future and
future.apply (for parallel tuning through a `future` plan) are optional.

## A first fit

```r
library(lineagedp)

# Half a year of made-up weekly observations with known lineages and a
# shake-up in week 14.
sim <- simulate_lineages(weeks = 26, flux_week = 14)

fit <- lineage_fit(
  sim$data,
  date = sim$info$date,
  label = sim$info$label,
  item_weights = sim$item_weights,
  part_weights = sim$part_weights,
  flux_dates = sim$flux_date
)

fit # short summary
lineages(fit, min_n = 5) # one row per lineage with 5 or more observations
plot(fit) # each lineage's share over time
adjusted_rand(fit$obs$lineage, sim$info$lineage) # agreement with the truth
```

The vignette, `vignette("lineagedp")`, walks through this example in more
detail. Every example below carries on from this one.

## Your data

`lineage_fit()` takes a long data frame with one row per item of each
observation:

| column  | what it holds                                          |
|---------|--------------------------------------------------------|
| `obs`   | the observation's id                                   |
| `item`  | the item                                               |
| `count` | how many copies of the item the observation has        |
| `part`  | optional: which part of the observation the item is in |

and, separately, a `date` for each observation and optionally a `label`. Both
are vectors named by observation id, or in the order the ids first appear in
`data`.

**Parts** keep groups of items apart: the same item in two parts counts as two
different items. A decklist has a main deck and a sideboard; a software project
has runtime and development dependencies. Leave the column out if your data has
no such split.

**Labels** are external names that are right most of the time: the community
name of a deck, the family name an antivirus vendor gives a sample. The model
treats a label as a second, noisy observation of the cluster, and uses it to
decide where to start the sampler each week. Labels are optional. An
observation can carry several names (from several sources, or overlapping
memberships): give `label` as a list of character vectors. If you know how
often the names are right, `label_accuracy()` measures it on data with a known
truth and `lineage_fit(label_accuracy = )` builds it into the name prior; the
vignette shows how.

**Observation weights** (`obs_weights`), such as survey weights, make an
observation of weight `w` count as `w` identical observations in its lineage's
size, item mix and carry. Weighted fits add a `weight` column to the results,
and `lineage_shares()` gives weighted shares.

## Setting it up for a domain

The model itself knows nothing about card games or anything else. What it needs
from you:

- **`item_weights`**, a named vector. Items found in almost every observation,
  whatever its lineage, add a lot of counts but say little about which lineage
  an observation belongs to. Give them a weight below 1. A weight of 0 drops an
  item.
- **`part_weights`**, a named vector, to count one part less (or more) than
  another.
- **`flux_dates`**, dates when you expect many lineages to change at once. For
  `flux_days` days after each (21 by default; set it to suit your domain) the
  carried prior is weaker (`flux_carry` instead of `carry`), so lineages can
  follow the change rather than be cut in two. If you don't know the dates,
  `flux_detect` lets the fit find its own flux slices (see
  [Sudden change](#sudden-change)).

Anything you don't name gets weight 1. `lineage_fit()` warns about a part
weight for a part that isn't in the data (most likely a typo) and about item
weights that name none of the data's items.

| domain    | observation | items                     | parts             | flux dates               |
|-----------|-------------|---------------------------|-------------------|--------------------------|
| card game | decklist    | cards (lands at 0.3)      | main, side (0.55) | set releases, bans       |
| surveys   | respondent  | issues taken a stance on  |                   | elections, major events  |
| malware   | sample      | imports, strings, packers |                   | toolkit releases         |
| software  | project     | dependencies              | runtime, dev      | major framework releases |

The simulated data above is set up like a card game: `sim$part_weights` counts
the `secondary` part (the sideboard) at 0.55, and `sim$item_weights` counts the
common `Base` items (the lands) at 0.3. Here is the same setup written out as
it would be for real decklists, with `part` set to `"main"` or `"side"` and a
character vector of lands:

```r
decks <- sim$data
decks$part <- ifelse(decks$part == "primary", "main", "side")
lands <- unique(grep("^Base", decks$item, value = TRUE))

land_weights <- setNames(rep(0.3, length(lands)), lands)
deck_fit <- lineage_fit(
  decks,
  date = sim$info$date,
  label = sim$info$label,
  item_weights = land_weights,
  part_weights = c(side = 0.55)
)
```

For surveys whose questions change over time, use `carry_items = "asked"`, so
that a question asked for the first time is not taken as evidence of a new
lineage.

## How the model works

Time is cut into slices, a week by default (`slice_days`; `origin` lines the
slices up with a given day, such as a Monday). Within a slice, observations are
clustered by a Dirichlet process mixture: each cluster has an item mix with a
Dirichlet prior, and a new observation joins an existing cluster with
probability proportional to the cluster's size times how well its items fit, or
starts a new one with probability proportional to `alpha`.

What ties the slices together is the prior each cluster brings into the next
slice:

- its **item counts** from earlier slices, decayed with a half-life of
  `half_life` days and then rescaled to a fixed total of `carry` weighted
  copies;
- its **size**, decayed the same way, which is its weight in the Chinese
  restaurant process. A cluster whose decayed size drops below `min_mass` is
  closed and cannot come back.

Rescaling the carried counts to a fixed total is the main design choice. A
lineage's prior is then equally firm whether it has 5 observations behind it or
500, so a big lineage does not swallow its neighbours and a small one is not
forgotten after one quiet week.

Each slice's item and label mixes are smoothed over only the items and labels
seen so far (`smoothing = "forward"`, the default), so nothing in a slice
depends on later data. `smoothing = "all"` smooths every slice over all the
data's items and labels, as the earlier JavaScript implementation did; its fits
can't be continued with `lineage_update()`. The two agree whenever every item
and label is already in the first slice.

### Sudden change

With `flux_dates`, the carry is weaker for `flux_days` days after each date.
With `flux_detect` (a prior probability between 0 and 1) the fit finds its own
flux slices instead: each slice has a hidden switch between `carry` and
`flux_carry`, drawn from its conditional after every sweep, and `fit$slices`
reports the switch's probability (`flux_p`) and evidence (`flux_lbf`).
`flux_prior` gives each slice its own prior, `flux_temper` weights the
evidence, and `flux_pool` restricts the switch to the items available in each
slice (a card pool), so a release that adds cards doesn't move it.

### Sampler options

All off by default:

- **`split_merge`**: split-merge proposals after each sweep. A split is kept
  only if both parts pass a signature test (`split_guard`), so a lineage with
  two builds stays one lineage. `fit$splits` lists the splits kept.
- **`merge`**: join lineages that run side by side with close item mixes.
  `fit$merges` lists them.
- **`restarts`**: run the sampler from several seeds and keep the run with the
  highest log joint (`fit$slices$log_joint`).
- **`greedy`**: greedy sweeps after the sampled ones, so each slice ends at a
  local mode.
- **`group_start`** (on by default): in each slice after the first,
  observations that share a label start together in one cluster.

`verbose = TRUE` prints a line after each slice.

## Looking at a fit

```r
summary(fit) # lineages, events, the biggest lineages and their signature items
head(lineage_shares(fit)) # each lineage's share of each slice
head(lineage_events(fit)) # births, splits, merges, offshoots, returns, deaths
head(slice_diagnostics(fit)) # per-slice counts and scores

biggest <- lineages(fit)$lineage[1]
sig <- signature_items(fit, sim$data, top = 5)
sig[sig$lineage == biggest, ] # the items that set the biggest lineage apart
drift <- item_drift(fit, sim$data, lineage = biggest)
round(drift$from_first, 2) # how far its item mix has moved from its first slice

plot(fit, "timeline") # events per lineage
plot(fit, "flow") # births, splits, merges and deaths as a flow
plot(fit, "drift", data = sim$data, lineage = biggest)
plot(fit, "clusters", data = sim$data) # one point per observation
plot(fit, "labels") # fitted lineages against their labels
plot(fit, "diagnostics")
```

`plot()` on a fit has nine views: `"shares"` (the default), `"timeline"`,
`"flow"`, `"variants"`, `"signature"`, `"drift"`, `"diagnostics"`, `"clusters"`
and `"labels"`. `autoplot()` draws the same views (all but `"labels"`) with
ggplot2. `plot_clusters()`, `plot_labels()` and `label_table()` are the
functions behind two of them, and `cluster_map()` gives the coordinates of the
cluster map.

`lineage_outcomes()` summarises an outcome of the observations by lineage, slice
by slice or over the whole fit: a rate for 0/1 outcomes (a win rate), a mean for
other numbers, or the share of each category for text (a vote choice), with
intervals and optional weights.

```r
# A made-up outcome: one planted lineage wins more often than the rest.
set.seed(1)
strong <- sim$info$lineage == sim$info$lineage[1]
won <- rbinom(nrow(sim$info), 1, ifelse(strong, 0.65, 0.45))

head(lineage_outcomes(fit, won, by = "lineage"))
plot(lineage_outcomes(fit, won))
```

## Adding new data

When the next week of decklists or a new survey wave comes in,
`lineage_update()` carries a fit on from its last slice instead of refitting
everything. Each fit keeps the state its sampler ended in (`fit$state`), so the
update starts exactly where the fit stopped, with the same settings. The earlier
observations keep their lineages, and new lineages are numbered on from the
fit's. New observations must be dated after the fit's last slice.

```r
# Fit the first 20 weeks, then add the last 6.
cut_date <- min(sim$info$date) + 20 * 7
early <- sim$info$date < cut_date
early_obs <- sim$info$obs[early]
late_obs <- sim$info$obs[!early]

first <- lineage_fit(
  sim$data[sim$data$obs %in% early_obs, ],
  date = sim$info$date[early],
  label = sim$info$label[early],
  item_weights = sim$item_weights,
  part_weights = sim$part_weights,
  flux_dates = sim$flux_date
)

# A fit can be saved and continued later.
path <- tempfile(fileext = ".rds")
saveRDS(first, path)

updated <- lineage_update(
  readRDS(path),
  sim$data[sim$data$obs %in% late_obs, ],
  date = sim$info$date[!early],
  label = sim$info$label[!early]
)

# The same lineages as the fit of everything at once.
identical(updated$obs$lineage, fit$obs$lineage)
```

The result is bit for bit the fit of all the observations at once, new items and
new labels included, however many updates it is split into.

To place new observations in the existing lineages without fitting them, use
`predict()`. It gives each observation's most probable lineage, or with
`type = "prob"` the probabilities, the chance of a new lineage and the log
predictive probability.

```r
late_data <- sim$data[sim$data$obs %in% late_obs, ]
head(predict(first, late_data, sim$info$date[!early]))
```

## Variants

A lineage often holds a few *variants*: versions that share its core but differ
in a handful of items. Two decks on the same shell with different finishers, or
a malware family with two payloads. `lineage_variants()` finds them by fitting
the same temporal model inside each lineage, one level down. Each variant
carries its item mix forward slice by slice, so a lineage that only drifts stays
one variant, while two versions in use side by side come apart. A new variant's
prior is the lineage's own item mix of the slice before, so only the items that
set it apart count as evidence for it. Observations never move to another
lineage.

```r
v <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights)
v # how many lineages were split
head(v$obs) # the variant of each observation (1 = the lineage's biggest)
v$variants # one row per lineage and variant
head(variant_shares(fit, v, lineage = biggest)) # its variants over time
```

`method = "pooled"` gives the earlier pass, which pools each lineage's
observations over time with the lineage's item mix as every variant's prior. It
ignores time, so it tends to cut a drifting lineage into eras.

Two lineages that share a large core can end up as one lineage however the
temporal model is tuned, because the shared items outweigh the few that differ.
`promote_variants()` gives such a variant a lineage of its own when it and the
lineage's biggest variant each have enough *signature items*: items in most of
one variant's observations and few of the other's. Only items that count in
full (item weight and part weight both 1) can be signature items, so in a card
game lands and sideboard cards don't count. Variants that differ only in how
many copies they hold are never promoted.

```r
p <- promote_variants(fit, sim$data, sim$item_weights, sim$part_weights)
p$offshoots # the promoted variants, their parents and their signature items
head(p$obs) # lineages after promotion
```

Given a fit, `promote_variants()` runs the pooled variants pass first. You can
also pass it variants from `lineage_variants()`. Pass both functions the same
weights as the fit.

## Trees of lineages

Three ways to get lineages within lineages, to any depth:

- **`lineage_tree()`** grows a tree inside each lineage of a fit by running the
  temporal variants pass again and again. Each node sheds *offshoots*; what is
  left stays with the node, so an observation can end at an inner node. A stop
  rule keeps an offshoot only if it has enough signature items. `tree_cut()`
  gives the groups at one depth, and `tree_consensus()` combines trees grown
  with different seeds into one.
- **`lineage_ncrp()`**, a temporal nested Chinese restaurant process, lets the
  data decide how deep the lineages go, as in a virus's named lineages
  (BA.2 > BA.2.12 > BA.2.12.1). Each node carries its item mix as a lineage
  does, and a new child starts from its parent's mix, so it pays only for the
  items it adds. Names can be paths, with one name term per level
  (`parse_paths()` splits them, with an alias table). `ncrp_cut()` cuts the
  tree at a depth.
- **`lineage_bhc()`**: Bayesian hierarchical clustering (Heller and Ghahramani
  2005), inside each lineage of a fit or over all observations, with an
  optional temporal likelihood.

```r
tree <- lineage_tree(fit, sim$data, sim$item_weights, sim$part_weights)
tree
head(tree_cut(tree, depth = 1))

trees <- lapply(1:3, function(s) {
  lineage_tree(fit, sim$data, sim$item_weights, sim$part_weights, seed = s)
})
tree_consensus(trees)

tsim <- simulate_tree(weeks = 30)
dates <- setNames(tsim$info$date, tsim$info$obs)
ncrp <- lineage_ncrp(tsim$data, dates, split_merge = 10)
ncrp # nodes by depth
head(ncrp$obs) # each observation's node and path ("2.6.14")
top <- ncrp_cut(ncrp, 1) # the partition at depth 1, as a flat fit
```

## Choosing settings

The defaults of `lineage_fit()` were set on weekly card-game data. The settings
you are most likely to change:

| argument       | default | what it does                                                    | change it when                                                     |
|----------------|---------|-----------------------------------------------------------------|--------------------------------------------------------------------|
| `slice_days`   | 7       | length of a slice, in days                                      | your data is much sparser (longer) or denser (shorter) than weekly |
| `half_life`    | 7       | days for a lineage's carried size to halve                      | lineages should survive longer gaps (raise) or fade faster (lower) |
| `carry`        | 500     | strength of the carried item mix, in weighted copies            | lineages are cut in two (lower) or merge with neighbours (raise)   |
| `dormant_half_life` | 14 | days for the carry of a lineage with no observations to halve | lineages that come back after a gap open new ones (lower)          |
| `revive`       | 0       | total prior weight of a quiet lineage coming back (0: off)      | lineages that come back after long breaks open new ones (raise)    |
| `revive_days`  | 84      | days away at which a quiet lineage's share of `revive` halves   | old lineages come back too rarely (raise) or too readily (lower)   |
| `revive_max_days` | 8 × `revive_days` | days away after which a pooled lineage is closed for good | long fits slow down as the pool grows (lower)                      |
| `revive_min_obs` | 5     | fewest observations (counted) for a lineage to be pooled        | small one-off lineages come back (raise)                           |
| `revive_label_weight` | 0.5 | share of its label memory a pooled lineage keeps             | new decks under an old name are absorbed (lower)                   |
| `flux_carry`   | 300     | the carry during a flux window                                  | lineages still break at flux dates (lower)                         |
| `flux_days`    | 21      | length of the flux window after each flux date, in days         | the change after a flux date takes shorter or longer to settle     |
| `alpha`        | 3       | prior weight of a new lineage in each slice                     | too many tiny lineages (lower) or new ones are missed (raise)      |
| `beta`         | 0.03    | smoothing of each lineage's item mix                            | rarely                                                             |
| `min_mass`     | 0.05    | a lineage whose decayed size falls below this is closed         | rarely; lower it to let lineages come back after long gaps         |
| `label_weight` | 1       | how much a label counts as evidence (0: only seeds the sampler) | labels are noisier (lower) or more reliable (raise) than items     |
| `label_beta`   | 0.5     | smoothing of each lineage's label mix                           | rarely                                                             |
| `min_label`    | 5       | labels seen fewer times than this are ignored                   | your data is small (lower) or full of one-off names (raise)        |
| `sweeps`       | 30      | Gibbs sweeps per slice                                          | seeds disagree (raise)                                             |
| `seed`         | 1       | seed of the sampler; same data and seed, same fit               | checking stability with `lineage_seeds()`                          |

Every argument, of every function, is described on its help page
(`?lineage_fit`, `?lineage_variants`, `?lineage_tree` and so on).

### Tuning

With no ground truth to score against, use held-out prediction. `holdout`
leaves some observations out and scores each by its log predictive probability,
both before its slice is fitted (`ahead`, a forecast) and after (`within`). A
carry that is too weak forgets what each lineage holds, and one that is too
strong can't follow a lineage that changes. `lineage_seeds()` refits with several
seeds and reports how well they agree, and `plot_seeds()` draws it.

`lineage_tune()` does this search for you, on any data. It fits many
configurations (a random joint search by default, or a grid) over a search
space (`tune_space()` gives the default one, and `tune_range()` sets a range of
your own), scores each fit, and recommends one. The default criteria need no
truth: held-out prediction (`"heldout"`), agreement between seeds
(`"stability"`) and half-sample agreement (`"halves"`). Given `truth`, such as
the known lineages of simulated data, `"labels"` scores the adjusted Rand index
against it; you can also pass a scoring function of your own. The same function
tunes the variants pass (`model = "variants"`), trees (`"tree"`), the nested CRP
(`"ncrp"`) and the baselines (`"baseline"`).

```r
tuned <- lineage_tune(
  sim$data,
  date = sim$info$date,
  label = sim$info$label,
  item_weights = sim$item_weights,
  part_weights = sim$part_weights,
  n = 6
)
tuned
summary(tuned) # the best configurations and which settings move the scores
plot(tuned)

best <- do.call(
  lineage_fit,
  c(list(sim$data, sim$info$date, sim$info$label), tuned$recommended)
)
```

`tuned$recommended` holds the domain settings passed to `lineage_tune()` as well
as the tuned ones, so the refit needs only the data. `tune_refit()` refits the
current and recommended settings, and `plot_compare()` draws two fits side by
side. Fits run in parallel with `cores` (forked processes, or a socket cluster
on Windows) or a `future` plan, with the same results whatever the backend.

## Baselines

`lineage_baseline()` fits three simpler models with the same sampler, for
comparison:

- `method = "rcrp"`: the plain recurrent CRP. Carried counts decay with the
  half-life, with no fixed-strength carried mix. With `label` it is the RCRP
  with names, and `group_start` switches the name-grouped start.
- `method = "static"`: one mixture over all the data, ignoring time.
- `method = "weekly"`: a mixture fitted to each slice on its own, with its
  clusters linked slice to slice by Hungarian matching on the Hellinger distance
  between their item mixes (`link_threshold`, `memory`).

The result is a `lineage_fit`, so every summary and plot works on it. Each is
tuned the same way as the main model, one method at a time, with its own default
search space (`tune_space("baseline", method = )`):

```r
tuned_weekly <- lineage_tune(
  sim$data,
  date = sim$info$date,
  model = "baseline",
  method = "weekly",
  item_weights = sim$item_weights,
  part_weights = sim$part_weights,
  n = 4
)
weekly <- do.call(
  lineage_baseline,
  c(list(sim$data, sim$info$date), tuned_weekly$recommended)
)
adjusted_rand(weekly$obs$lineage, sim$info$lineage)
```

## Speed

- `options(lineagedp.threads = k)` builds the split-merge neighbour table and
  scores `lineage_bhc()`'s candidate merges on `k` threads. Results are the same
  for any `k`.
- `lineage_tune()`, `lineage_variants()` and `lineage_tree()` take `cores`.
- `options(lineagedp.bhc_fast = TRUE)` rearranges `lineage_bhc()`'s temporal
  terms for a further speed-up (equal in exact arithmetic; log r differs by about
  1e-10).

Every speed-up in `NEWS.md` is checked bit for bit against the previous version
on whole fit objects.

## Function index

| task              | functions                                                                                                                                                                          |
|-------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| fit lineages      | `lineage_fit()`, `lineage_update()`, `predict()`                                                                                                                                   |
| summarise a fit   | `summary()`, `lineages()`, `lineage_shares()`, `lineage_events()`, `signature_items()`, `item_drift()`, `item_mix()`, `slice_diagnostics()`, `lineage_outcomes()`, `label_table()` |
| plot              | `plot()`, `autoplot()`, `plot_clusters()`, `cluster_map()`, `plot_labels()`, `plot_compare()`, `plot_seeds()`                                                                      |
| variants          | `lineage_variants()`, `promote_variants()`, `variant_shares()`                                                                                                                     |
| trees             | `lineage_tree()`, `tree_cut()`, `tree_consensus()`, `lineage_ncrp()`, `ncrp_cut()`, `parse_paths()`, `lineage_bhc()`                                                               |
| tuning and checks | `lineage_tune()`, `tune_space()`, `tune_range()`, `tune_refit()`, `lineage_seeds()`, `adjusted_rand()`, `hellinger()`, `label_accuracy()`                                          |
| baselines         | `lineage_baseline()`                                                                                                                                                               |
| simulated data    | `simulate_lineages()`, `simulate_tree()`                                                                                                                                           |

## The paper

lineagedp is the implementation of the model in the accompanying paper,
*Tracking strategies through time in composite choices: a temporal Dirichlet
process mixture with lineages and builds*, which applies it to trading card
game metagames. The paper's model, its baselines (`lineage_baseline()`), its
tuning (`lineage_tune()`) and its scores (`adjusted_rand()`) all run with this
package. Every method in the paper is tuned the same way: on the same shared
simulated replicates, with the same tuning budget, picking by the adjusted Rand
index against the simulated truth.

The simulated replicates come from a separate simulator, written in JavaScript,
that builds metagames from real decklists. It is released with the paper's
code, together with its configuration, the seeds of every replicate and
checksums of the replicates, rather than in this package. The package's own
simulators, `simulate_lineages()` and `simulate_tree()`, are small stand-ins
for examples and tests.

The package began as a port of the paper's earlier JavaScript sampler.
`smoothing = "all"` with `dormant_half_life = Inf` reproduces that
implementation's model, and the golden tests in `tests/testthat` check the
package against its output for the same seed, with `rng = "mulberry32"`, the
random number generator that implementation used. By default the samplers draw
from R's Mersenne Twister.

## Development

- R code follows the tidyverse style, formatted with
  [air](https://posit-dev.github.io/air/) (`air.toml`, 80 columns); C++ follows
  the Google style, formatted with clang-format (`.clang-format`).
- Readability and speed changes must not change results: each is checked with
  `identical()` on whole result objects against the previous version.
- Tests run with `devtools::test()` or `R CMD check`; GitHub Actions runs
  `R CMD check` on Linux, macOS and Windows for every push and pull request to
  `main`.
- Changes are listed in `NEWS.md`.

## Licence

MIT. See `LICENSE.md`.
