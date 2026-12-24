# lineagedp (development version)

* The samplers now draw from R's own random number generator, the Mersenne Twister, instead of mulberry32,
  which repeats after 2^32 draws and gives only 44% of the 32-bit values. **A seed therefore gives a
  different fit than before.** The new argument `rng = "mulberry32"` of `lineage_fit()`,
  `lineage_baseline()`, `lineage_variants()`, `promote_variants()`, `lineage_tree()`, `lineage_ncrp()` and
  `lineage_bhc()` repeats earlier fits bit for bit; `lineage_tune()`, `tune_compare()` and `lineage_seeds()`
  pass it on from `...`. The generator is set from `seed` in the same way whatever `RNGkind()` the session
  uses, and the session's random number stream is left as it was (tuning through the future package used to
  move it on). `lineage_update()` goes on with the
  generator of the fit, which for fits made by earlier versions is mulberry32. Seeds go up to 2^31 - 1 (as
  before, 2^32 - 1 with mulberry32), and every one of these functions now checks its seed.

* `lineage_events()` dates a death when the lineage can no longer come back as itself: the slice at whose
  end the sampler closed it, because its carried size fell below `min_mass` outside the revival pool, or
  because it was in the pool longer than `revive_max_days`. Until then a quiet lineage is dormant: one
  still open at the end of the fit, pooled or not, has no death, and a merged lineage ends with its merge
  only. Deaths used to be the last slice with observations; that slice is now the new `last_seen` column,
  and fits that do not record closures (made by earlier versions, and the static and weekly baselines)
  keep the old rule. Fits record their closures in a new `closed` table, and `lineage_update()` joins
  them. `summary()` counts the new deaths; the timeline and flow plots still mark a death where the
  lineage's line or band ends, at `last_seen`.

* `predict()` stops with an error when given `label` for a fit made with `label_accuracy` or with several
  labels per observation: its label term is the flat prior's for one label, which is not those fits'.
  Without `label` such fits are placed by their items as before.

* A merge (`merge = TRUE`) with revival on now passes the merged lineage's observation counts to the
  lineage it joins, so they count towards `revive_min_obs` and the revival weight; before, the survivor
  kept only its own. A pooled lineage that had observations join and leave within a slice has its slice
  counts cleared at the end of the slice (weighted counts could leave a rounding residue there). Held-out
  observations are scored faster, with the same scores bit for bit: the sampler reads lgam from its
  caches and tables. The baselines no longer build the saved state that `lineage_update()` would need,
  as they cannot be continued.

* New `revive`, `revive_days`, `revive_max_days`, `revive_min_obs` and `revive_label_weight` in
  `lineage_fit()` and `lineage_baseline(method = "rcrp")`: revival of quiet lineages, off by default
  (`revive = 0`, fits bit for bit as before). A lineage with `revive_min_obs` (default 5) or more
  observations, counted whatever its `obs_weights`, goes into a revival pool instead of being closed. A
  pooled lineage has a prior weight of `revive * r / R`, with `r = n / (1 + days away / revive_days)` and
  `R` the sum of `r` over the pool, so the total weight of coming back is `revive`, shared by size and
  falling with time away. Its item mix is frozen at the carry it had faded to by `dormant_half_life` when it
  went in (it does not jump back to the full carry), and it keeps `revive_label_weight` (default 0.5) of its
  label memory, so its name still helps it come back; 0 keeps none, so only its items can. A pooled lineage
  away more than `revive_max_days` (default `8 * revive_days`, where its share has fallen to a ninth) is
  closed for good, so the pool no longer grows without end. `lineage_update()` continues such fits
  exactly, and continues a fit made with the first form of revival (pooled for ever, on weighted counts,
  at the full carry, with no label memory) as closely as it can, with a warning; `predict()` does not cover
  them yet. `tune_space(revival = TRUE)`, and `lineage_tune()` when `revive` above 0 is given, search
  `revive` from 0 to 3, `revive_days` from 2 to 52 slices, `revive_max_days` from 8 to 416 slices,
  `revive_min_obs` from 2 to 20 and, with labels, `revive_label_weight` from 0 to 1. Fits with revival take
  about 15% longer than fits without it: pooled lineages that get no observation are scored once per slice
  instead of in every sweep (bit for bit the same fits). Revival with `label_accuracy` no longer crashes.
  `tune_compare()` given revival settings no longer passes them to the static and weekly baselines, which
  refuse them, and `lineage_baseline()` checks the revival settings before using them.

* New `tune_compare()` tunes `lineage_fit()` and the baselines (`"rcrp"`, `"static"`, `"weekly"`) the
  same way, so that a comparison between them is not one between a tuned and an untuned method. Every
  method gets the same search budget, seeds, held-out observations, halves and criteria; arguments in
  `...` go to each method that takes them, and `spaces` and `args` set a method's own. With a static or
  weekly baseline in the comparison, every method scores held-out observations within their slice (they
  have no earlier slice to forecast from), so the held-out scores measure the same thing. The result has
  each method's recommended and default settings side by side, its recommendation against a `reference`
  method seed by seed, and every configuration ranked over the pool.

* `lineage_tune()` takes a table of configurations: give `space` as a data frame, one column per setting
  and one row per configuration, and each row is fitted as given (configuration 0 is still added). This
  fits a partial grid, settings that move together, or the best rows of an earlier run.

* The default search spaces (`tune_space()`) set the time settings in slices: `half_life` from half a
  slice to two slices, which is 3.5 to 14 days on weekly slices as before, but 45 to 182 days on quarterly
  ones. `lineage_tune()` reads `slice_days` from `...`. When dormant fading is turned on, by giving a
  finite `dormant_half_life` in `...`, the space for `lineage_fit()` also has `dormant_half_life` from one
  slice to eight (7 to 56 days on weekly slices). Without it the space is as before, so a run with the
  default arguments on weekly slices gives the same results.

* `lineage_fit()` has a new argument, `dormant_half_life`, for lineages that go quiet for a few slices and
  come back changed. The carry held a silent lineage's item mix at full strength however long it was
  away, so a lineage that changed while silent came back to its old mix and its observations opened a new
  lineage. With a finite `dormant_half_life` the carry of a lineage silent for `s` slices is `carry *
  0.5^(s * slice_days / dormant_half_life)`, back to the full carry once it has observations again.
  Lineages observed in every slice are fitted exactly as before. `predict()` and `lineage_update()` follow
  it. The default is 14 days, so fits of data in which a lineage goes silent change; `dormant_half_life =
  Inf` gives the earlier fits bit for bit, and `lineage_update()` continues a fit saved by an earlier
  version with `Inf`. On simulated panels (7 scenarios, 10 seeds each) a lineage that returns after a gap
  keeps its identity in 90% of cases, up from 79%, with births, splits and deaths unchanged.

* Code readability pass with no change in results. R follows the tidyverse style (formatted with air,
  80 columns; `air.toml`), C++ the Google style (clang-format; `.clang-format`), and comments are
  rewrapped to 80 columns. The longest functions are split into short helpers: `fit_temporal()` (argument
  checks, per-observation inputs, labels, split-guard signatures, card pool, merges), `lineage_tune()`
  (checks, held-out draws, halves, job arguments, scoring) and `lineage_tree()` (checks and the stop rule).
  Small argument-check predicates are in `R/checks.R`. Checked with `identical()` on whole result objects
  against the previous version (tuning fits on the shared simulated replicates, weekly baseline, variants,
  trees, every exported function and plot, and the error messages of bad arguments), and the help pages
  have the same text.

* Faster with the same results, bit for bit: `lineage_fit()` about 22% less time on the tuning pass's
  configurations (24 fits of the shared simulated replicates, names and cards only, every flux setting, 4 at
  once: 220 s to 171 s), `lineage_tree()` 20-35% less, `lineage_variants()` 3-6% less, and `item_mix()`
  2-3 times faster. The sampler keeps lgam of cluster totals and the label term's log ratios in tables by
  argument, sizes its lgam table to the vocabulary, and the label-guided start reads each cluster's cached
  lgam; row weights take one `match()`; `lineage_tree()`'s gate counts the items each observation holds in
  one pass; `item_mix()` adds each cell in C++ in data order with `sum()`'s accumulator; and `lineage_fit()`
  converts the observation ids once and reorders rows only when they are out of order. Checked with
  `identical()` on whole fit objects (state and generator included) against the previous version.

* `lineage_baseline(method = "weekly")` is about three times faster (a full tuning replicate: about 30 s
  to about 9 s), with the same fits bit for bit. Each slice's rows are found once, not searched for in
  every slice, and the linking bookkeeping (item mixes, cluster mixes, Hellinger costs and the Hungarian
  algorithm) is in C++, summing the same numbers in the same order as the R it replaces.

* `lineage_outcomes()` uses a fit's `obs_weights` when no `weights` are given (`weights = 1` counts every
  observation once), and the flow view (`plot(fit, "flow")`, `autoplot(fit, "flow")`) draws bands as wide
  as their summed weights and picks the heaviest lineages. Fits without weights are unchanged.

* `plot(fit, "flow")` and `autoplot(fit, "flow")` draw the births, splits, merges and deaths of lineages
  as a flow over time. Each of the `top` biggest lineages is a band as wide as its observations in each
  slice, stacked by descent, so a split or offshoot grows out of its parent's edge and a dying lineage
  narrows to nothing; the rest are pooled as "other". Events from `lineage_events()` are marked on the
  bands, and merges are dashed arrows into the lineage joined.

* `lineage_fit()` takes survey weights for observations through `obs_weights`: an observation of weight `w`
  counts as `w` identical observations in its lineage's size, item mix and carry, and in its own placement
  (the weighted pseudo-likelihood). Weights are rescaled to average 1 within each slice, and labels and
  held-out scores stay unweighted. Weighted fits add a `weight` column to `obs`, `clusters` and
  `lineages()`, and `lineage_shares()` gives weighted shares. `lineage_update()` takes `obs_weights` for
  the new observations, and a weighted fit continued with it is still the weighted fit of everything, bit
  for bit. Fits without weights, or with all weights equal, are unchanged bit for bit.

* **Forward smoothing is the new default, and fits change.** `lineage_fit(smoothing = "forward")` smooths
  each slice over only the items and labels seen so far: `beta` per token of the observations of that slice
  and earlier ones, and `label_beta` per label whose running count has reached `min_label` by then (an
  observation whose label reaches `min_label` only later is unlabelled in its slice). Tokens are numbered by
  the slice they first appear in, labels by the slice they come into use. The default strength of the
  label accuracy prior and the default mass of a card pool follow the names and items seen so far in the
  same way. No slice then depends on later data, so held-out `ahead` scores use nothing from the future,
  and a fit of the first weeks is the start of a fit of a longer period, bit for bit. `smoothing = "all"`
  is the earlier model (the paper's JavaScript), and its fits are bit for bit as before (checked on 60
  fits across the sampler's options against the previous version); the golden tests now ask for it. The
  two agree when every item and label is seen in the first slice. `lineage_baseline(method = "rcrp")`
  takes `smoothing` too, with the same default.

* `lineage_update(fit, data, date)` adds observations dated after a fit's last slice, such as next week's
  decklists or a new survey wave, without refitting the earlier slices. Every fit now keeps the state its
  sampler ended in (`fit$state`: the open lineages' carried item and label counts, the random number
  generator, the vocabulary, and with `merge` the merge step due after the last slice), and the update
  starts the sampler from it with the fit's settings. The continued fit is bit for bit the fit of all the
  observations at once with the same seed (lineages, slices, held-out scores, merges, splits and state),
  new items and new labels included, however many updates it is split into. A fit with `restarts` keeps
  every run (`fit$runs`), and the update continues each and picks the best over all slices, as one fit
  does. This is tested across every sampler option, with rows in any order, on the paper's golden data at
  every cut, and on 600 random settings and cut points. Fits with `smoothing = "all"` cannot be updated.

* `predict(fit, newdata, date)` scores observations dated after a fit against the lineages it ended with,
  without fitting them: each one's most probable lineage, the probability of a new lineage, and its log
  predictive probability (the held-out `ahead` score).

* New `lineage_outcomes()` summarises an outcome of the observations by lineage, slice by slice or over the
  whole fit: a rate for 0/1 outcomes (win rate), a mean for other numbers, or the share of each category for
  text (vote choice), with intervals and optional per-observation weights (survey weights, games played).
  `plot()` and `autoplot()` draw it, with the pooled outcome of all observations for comparison.

* `lineage_fit()`: a flux date now marks the slice that holds it when `slice_days` is not a whole number
  (whole-day slices are unchanged). `sweeps` must be a finite whole number (`Inf` used to run no sweeps), and
  `restarts` whose seeds would pass 2^32 stop before the first run instead of partway through.

* `lineage_bhc()` places held-out observations faster with the same scores: each placement step reads only
  the observations it needs, takes the absent-feature sums only at the cluster sizes used, and builds each
  cluster's statistics with one sort.

* `lineage_fit()` checks its input more closely: `data` that is not a data frame, an infinite `count`, or
  data where every row has weight 0 is now an error with a clear message. A `part_weights` entry for a
  part not in the data warns (it is most likely a typo, such as `sideboard` for `side`), and so do
  `item_weights` that name none of the data's items. Item weights that name more items than the data
  holds, such as every land in the game, are still fine.

* Builds on macOS and Windows: BHC used `lgamma_r`, which only glibc declares.

* `hellinger()` of a mix with itself is exactly 0 on every platform (it was 1.5e-8 on macOS).

* `lineage_bhc()` no longer crashes R when `carry > 0` and a date is missing: it stops with an error.

* `lineage_bhc()`: `exact_max` must now be a whole number of at least 2 x `min_size`. Randomized BHC no longer
  clusters a whole large group exactly (n^2 time and memory) when its sample has no balanced split: a set of
  more than 2 x `exact_max` observations is cut into two random halves instead. Smaller sets, and every set
  with a usable split, get the same tree as before.

* Faster with the same results: randomized BHC copies only the sampled observations' statistics, merged
  statistics are freed once used, `flux_detect`'s switch sums over the slice's items only, and closed
  lineages free their label counts.

* `lineage_fit(restarts = )`: run the sampler from that many seeds (restart `r` from
  `seed + 100000 (r - 1)`) and keep the run with the highest log joint, as an EM fit of a latent class model
  keeps its best start. Every fit now reports each slice's log joint at the end of its sweeps in
  `slices$log_joint`; computing it draws no random number, so fits are bit for bit as before. `restarts`
  can be tuned with `lineage_tune()` like any other argument.

* `lineage_fit(greedy = )`: that many greedy sweeps (iterated conditional modes) after the sampled sweeps of
  each slice, so each slice ends at a local mode of its log joint and an observation between two lineages
  goes to the more probable one instead of being placed by a draw. Off (0) by default, bit for bit as
  before.

* `lineage_bhc()`: Bayesian hierarchical clustering (Heller and Ghahramani 2005), inside each lineage of a
  fit or over all observations, with an optional temporal likelihood (`carry`, `half_life`) and a label-free
  cut where a merge's posterior falls below 0.5. Groups larger than `exact_max` use randomized BHC; there the
  sampled observations keep the side the sample tree gave them.

* `lineage_bhc()` is faster with the same tree. Candidate merges are scored on `options(lineagedp.threads)`
  threads, pairs are scored without building their merged statistics, and the temporal likelihood reuses
  each cluster's cached running sum for the slices before the other cluster starts. All of this is bit for
  bit the same as before. `options(lineagedp.bhc_fast = TRUE)` also rearranges the temporal terms (equal in
  exact arithmetic, log r differs by about 1e-10). Temporal BHC on 4,000 MTGO Standard lists went from
  932 s to 185 s on 4 threads, and to 53 s with `lineagedp.bhc_fast`, with an identical tree.

* `lineage_variants(carry_items = "asked")`, the same option for the temporal variants pass. Without it, a
  change in the item set cuts a lineage into one variant per era: on the CES cross-sections both big
  lineages split into a 2006-13 and a 2014-25 variant at the 2014 change of questions.

* `verbose` progress for long runs. `lineage_fit(verbose = TRUE)` prints a line after each slice (its
  observations, the lineages used and still open, and the time elapsed). `lineage_tune(verbose = TRUE)`
  now reports each fit as it finishes, with the fits done out of the total, the time elapsed and a rough
  time left; with `backend = "cluster"` or `"future"` fits are reported batch by batch (one fit per
  worker). `lineage_variants(verbose = TRUE)` reports each lineage it splits. Quiet by default, and
  progress never changes a result: fits are bit for bit the same with and without it.

* `lineage_fit()` gains `flux_detect`, shock detection: instead of being given `flux_dates`, the fit finds
  its own flux slices. Each slice after the first has a hidden switch between `carry` and `flux_carry`,
  drawn after every sweep from its conditional given the slice's assignments (the carried lineages'
  Dirichlet-multinomial item marginals at each strength, with prior probability `flux_detect`). `slices`
  gains `flux_p`, the switch's mean conditional probability. Off by default (`flux_detect = 0`): fits are
  bit for bit as before.

* `lineage_fit()` gains `flux_prior` and `flux_temper` for shock detection. `flux_prior` gives each slice its own
  prior probability of a shock (a named vector keyed by slice start date), for a prior computed outside the fit
  such as lineage-free weekly churn; `flux_temper` weights the switch's evidence. `slices` gains `flux_lbf`, the
  switch's mean evidence. Off by default: fits are bit for bit as before.

* `lineage_fit(carry_items = "asked")` for data whose item set changes over time, such as surveys that add
  and drop questions. Each slice's carried mix is rescaled over the items present in that slice, and an
  item seen for the first time gets the same prior in every lineage (its share of the slice's pooled mix).
  With the default (`"all"`, fits unchanged bit for bit), a new item has no carried weight in any lineage,
  so it counts as evidence for a new lineage: on the CES cross-sections 2006-2025 the left lineage was
  replaced by a new one in 2019-21, when the question set changed, though its answers had not. With
  `"asked"` the left and right lineages run unbroken through 2025 in every seed.

* `lineage_tune(model = "variants")` and `model = "tree"` (with one lineage fit): the `"stability"` score
  leaves out pairs of seeds where neither fit splits anything, as the per-seed values in `by_seed` already
  did. Before, one such pair made the whole score `NA`, so with three or more seeds a configuration that
  split in some seeds but not others dropped out of the ranking. With two seeds (one pair) nothing changes.

* Faster split-merge moves, with the same fits bit for bit (checked against the previous version on 43 fits
  across settings, and on the SARS-CoV-2 sample at 100 and 500 a week). During a move the per-token holder
  lists that only the Gibbs draw reads are brought up to date once at its end instead of after every
  observation moved; `lgam` values of cluster counts are kept in a 16,384-slot table by argument, so a count
  that comes back as observations go out and in is not recomputed; a move's slice term sums over the slice's
  tokens rather than the whole vocabulary; and new clusters' token maps no longer allocate on a lookup. On
  the SARS-CoV-2 sample: `lineage_tree()` at 500 a week 78 s to 50 s, `lineage_variants()` 16.5 s to 10.8 s,
  and a split-merge `lineage_fit()` (carry 300, `split_merge = 20`) at 100 a week 162 s to 74 s.

* `tree_consensus()` clusters distinct path patterns (observations with the same node in every run) rather
  than observations, weighting each by its count, and builds the distances in C++ without a full matrix. On
  a 12,000-observation lineage with 20 runs, peak memory fell from 6.0 GB to 0.9-1.6 GB and time from
  190-256 s to 10-15 s. Ties in the average-linkage clustering (common, as co-associations are multiples
  of 1 / runs) are now broken in a fixed order, so the result no longer depends on the order of the
  observations or of the runs. Before, shuffling the observations of the first tree could change the
  consensus (ARI down to 0.28 with 2 runs, 0.66 with 20 on random tree sets); results can differ from
  earlier versions where those ties decided a split.
* Removed options that tests showed to be dead ends:
  - `lineage_fit()` loses `anneal` and `anneal_temp`. Annealing added nothing to guarded split-merge in the
    paper's simulation (lineage ARI 0.992 with or without it).
  - `lineage_ncrp()` loses `anneal`, `anneal_temp` and `split_far`. Neither raised the clade score on
    SARS-CoV-2 over 3 seeds. Fits at the old defaults are unchanged bit for bit.
  - `tree_consensus()` loses `gate` and the arguments only the gate used (`data`, `signature`, `hi`, `lo`,
    `item_weights`, `part_weights`). It is now always the plain consensus, which on MTGO scored the same as
    the gated one and was more stable. `tree_consensus(trees, data)` must become `tree_consensus(trees)`.
* `options(lineagedp.threads = k)` builds the split-merge nearest-neighbour table on `k` threads (default 1).
  Each observation's neighbours are computed as with one thread, so fits are identical for any `k`. A
  12,000-observation one-slice fit with split-merge went from 22.9 s to 15.7 s with 4 threads.
* `lineage_ncrp()` refuses an `NA` in `holdout`, as `lineage_fit()` does. Before, the sampler held the
  observation out but `heldout` listed it with `obs` `NA`.
* `parse_paths()` expands an alias whose expansion starts with the alias itself (`X` to `X.9`) once, rather
  than on each of its 20 passes.
* Faster sampler, with the same lineages for a fixed seed (checked bit for bit against the previous
  version). The split-merge nearest-neighbour table keeps only each observation's 10 best matches while it
  scans instead of sorting every pair, and reads the slice's observations from one packed array: 3.3x faster,
  and it was the largest cost of a one-slice (static) fit with split-merge. The first sweep of a slice,
  which starts from one cluster per unlabelled observation, reuses `lgam` values whose argument repeats:
  about 1.6x faster. Clusters opened in a slice switch from a hash map to arrays once they hold a quarter of
  the vocabulary. One-slice fits with split-merge on SARS-like data (69 items per observation): 4,000
  observations in 3.5 s instead of 7.2 s, 12,000 in 21.8 s instead of 47.2 s.
* `lineage_tune(model = "tree")` and `model = "variants"` take a list of lineage fits in `fit`, one per seed.
  Seed `k` splits fit `k`, and `"stability"` then compares whole paths across the fits, so it counts the
  noise from refitting the lineages as well as the tree's own. With a single fit, stability only compares
  splits of that one fit, which overstated the tree's stability on MTGO (0.96 in tuning against 0.84-0.88
  across seeds' fits).
* New `tree_consensus()`: combines `lineage_tree()` runs grown with different seeds on the same fit into one
  tree. Inside each lineage it cuts top-down on the co-association of observations across runs (average
  linkage, `cut = 0.5`). With `gate = TRUE` (the default when `data` is given), each consensus child must also pass
  the tree's stop rule. `tree_cut()` accepts the result. On MTGO Standard, 20 seeds of the tuned tree with the
  gated consensus raised the within-lineage agreement between seed sets from 0.82 to 0.95.
* `lineage_ncrp(top = )` anchors the top level: each observation's top-level lineage is fixed (for example
  to a `lineage_fit()`'s lineages, by passing the fit), and the nested CRP learns only the levels below it.
  Anchored lineages stay open while they still have observations to come, and split-merge never moves an
  observation between them. `NA` leaves an observation free.
* New `lineage_tree()`: grows a tree of unknown depth inside each lineage by running the temporal variants
  pass recursively. Each node sheds *offshoots* round after round; what is left stays with the node, so an
  observation can end in an inner node (as a B.1 genome keeps the Pango name B.1). A stop rule keeps an
  offshoot only if it has `signature` items held by at least `hi` of it and at most `lo` of the rest of its
  node; with `regroup = TRUE` each offshoot is first rebuilt from its candidate items, since the sampler's
  branches are seldom pure. `gate = FALSE` keeps every split. `tree_cut()` gives the groups at one depth.
  `holdout` leaves observations out of growing the tree, then places each by item mix and scores it (the
  `heldout` table). `lineage_tune(model = "tree")` tunes trees on `"heldout"` and `"stability"`, with the
  default space `tune_space("tree")`.
* `lineage_variants(method = "temporal")` looks up each lineage's data rows once instead of matching over
  all rows per lineage; results are unchanged.
* New `lineage_ncrp()`: a temporal nested CRP. Lineages form a tree of unknown depth, not one level. Every
  node carries its item mix from slice to slice, as a lineage does in `lineage_fit()`. An observation can stop
  at an inner node. A new child starts from its parent's carried mix (`base`). Names can be paths, such as
  Pango lineages, MeSH tree numbers or patent classes, with one name term per level. Optional split-down and
  merge-up moves are available (`split_merge`). The sampler is a new C++ file, `src/dpncrp.cpp`.
  `dptemporal.cpp` is untouched, so `lineage_fit()` fits are bit for bit unchanged. Helpers:
  - `ncrp_cut()` cuts the tree at a depth;
  - `parse_paths()` splits dotted names, with an alias table such as the Pango alias key;
  - `simulate_tree()` simulates data with a known tree.

* New `lineage_baseline()`: three baselines fitted with the package's own sampler, so they can be compared
  with `lineage_fit()` and tuned the same way. `"rcrp"` is the plain recurrent CRP (the decayed carried
  counts as the prior, no fixed carry: the JavaScript's `rho = 1, tight = 0`, now ported to the C++
  sampler; `lineage_fit()` is bit for bit unchanged), with names and the name-grouped start when `label`
  is given. `"static"` is one mixture over all the data. `"weekly"` fits each slice on its own and links its
  clusters of `min_size` or more by Hungarian matching on the Hellinger distance of their item mixes
  (`link_threshold`, `memory`); smaller clusters are rogue. `lineage_tune(model = "baseline", method = ...)`
  tunes them, with default spaces from `tune_space(model = "baseline", method = ...)`; for the static and
  weekly baselines `"heldout"` scores within the slice.
* Plots and a summary for fits. `plot()` on a `lineage_fit` gains `type`, with six views: `"shares"` (the
  default, as before, now also `style = "stacked"`), `"timeline"` (births, splits, merges, returns and deaths per
  lineage), `"variants"` (a lineage's variants, or builds, over time), `"signature"` (the items that set each
  lineage or variant apart), `"drift"` (one lineage's item mix slice by slice) and `"diagnostics"` (per-slice
  counts and held-out scores). `autoplot()` draws the same views with ggplot2 (in Suggests). `plot_seeds()` draws
  the agreement between the seeds of `lineage_seeds()`.

* `plot_clusters()` (also `plot(fit, "clusters")`) maps the observations, one point each, placed by item mix
  (the first two principal components of the square-root item mixes, so distances approximate Hellinger
  distances) and coloured by lineage, or by variant within one lineage. `slices` maps a window.
  `cluster_map()` gives the coordinates.

* `plot_labels()` (also `plot(fit, "labels")`) and `label_table()`: fitted lineages against the labels of their
  observations, or any labels you pass, as a heat map of each label's share in each lineage.

* Tuning diagnostics. `lineage_tune()` results gain `by_seed`, each criterion seed by seed (stability per seed is
  its mean agreement with the other seeds; the means are the scores, as before). `plot()` on a `lineage_tune`
  gains `type = "pairs"` (every pair of criteria and the lineage count), `"count"` (each criterion against the
  lineage count), `"heatmap"` (a criterion over two settings, binned, nothing smoothed) and `"seeds"` (the spread
  between seeds of the best configurations). `tune_refit()` refits the current and recommended settings, and
  `plot_compare()` draws two fits side by side (`"shares"`, `"timeline"`, `"clusters"`) or as a cross-table of
  their lineages (`"crosstab"`).

* `summary()` on a `lineage_fit`: lineages and variants, events, the biggest lineages with their share, peak
  share and signature items, the settings and diagnostics, with a print method.

* `lineage_fit()` with `split_merge` above 0 now records the splits the sampler keeps: `fit$splits` has the slice,
  the new lineage and the lineage it was split from, for each accepted split whose new lineage still has
  observations at the end of the slice. Output only: fits are unchanged.

* New functions behind the plots: `lineage_events()` lists the events of each lineage. Splits and merges are
  read from the fit. The plain Gibbs fit never splits a lineage, so a new lineage close (Hellinger distance
  `near`, 0.65) to a lineage of the slice before is marked as an inferred `offshoot` of it. Also
  `signature_items()`, `item_drift()`, `variant_shares()` and `slice_diagnostics()`.

* `lineage_fit()` can build measured name accuracy into the name prior (`label_accuracy`, off by default; fits
  without it are bit for bit the same). Each lineage has a latent own name, uniform over the names and summed
  out, and given it a Dirichlet name mix with mean `p` on the own name and `(1 - p) / (L - 1)` on each other
  name, of total `label_strength`. A single accuracy, or per-name accuracies (a named vector with one unnamed
  default). `label_accuracy_half_life` pulls the accuracy towards `1 / L` (the flat prior) with distance in days
  from `label_accuracy_date`, for accuracy that drifts after the calibration period. New `label_accuracy()`
  measures it where a truth is known: the accuracy and strength by beta-binomial maximum likelihood over the
  true lineages (the prior's own two numbers, so this is empirical Bayes), per-name accuracies shrunk towards
  them, and the confusion between names. Own names are the true names or each lineage's most common name, so a
  calibration fit works too. On simulated data a fit with the prior takes about twice as long as without.

* `lineage_fit()` uses far less memory on large vocabularies. A cluster opened in the current slice now
  stores only the tokens it holds, and gets full-vocabulary arrays only if it is still open at the end of
  the slice. The first slice starts with one cluster per unlabelled observation, which with dense arrays
  ran to gigabytes. Fits are bit for bit the same. On 61k EMBER2024 malware samples (23k imports) peak
  memory fell from 4.0 to 1.6 GB at about the same speed; 122k samples (38k imports), which ran out of
  memory on a 15 GB machine, fit in 2.9 GB. Split-merge fits are about 20% slower.

* `lineage_fit()` takes several names per observation: give `label` as a list of character vectors. Each
  name in an observation's bag is a further noisy observation of its cluster, scored one after another under
  the cluster's Dirichlet-multinomial name mix (tempered by `label_weight`), so overlapping memberships and
  names from several sources can be used together. `min_label` counts the observations carrying each name;
  rarer names are dropped from the bags. The first kept name guides the label-guided start. The output
  shows a bag as its names joined by `"|"`, and `lineages()` takes the majority over the single names.
  Bags of one name give exactly the single-label fit.

* New `lineage_tune()`: tunes `lineage_fit()` (or `lineage_variants()`, with `model = "variants"`) on any
  data. It fits a random joint search (default, `n = 30`) or a grid over a search space, by default the
  ranges of Paper 1's sensitivity analysis (`tune_space()`; set your own with value vectors and
  `tune_range()`), and the current settings as configuration 0. Each fit is scored by label-free
  criteria, averaged over `seeds`: held-out log predictive one slice ahead (`"heldout"`), agreement between
  seeds (`"stability"`) and half-sample agreement (`"halves"`); also agreement with reference labels
  (`"labels"`, given `truth`) and scoring functions of your own. The recommended configuration is the
  Pareto-optimal one with the best mean percentile rank over the criteria (`select = "balanced"`), or the
  best on the first criterion, or your own rule. Fits run in parallel through forked processes, a socket
  cluster (Windows) or a `future` plan, with the same results whatever the backend. `item_weight`,
  `part_weight` and `evidence` (tempering) can be tuned as extra settings. `print()`, `summary()` (the best
  configurations and how much each setting moves each criterion) and `plot()` methods.

* `lineage_fit()` gains guarded split-merge, off by default (`split_merge = 0`), as in Paper 1's check on the
  reported fit and the JavaScript (`SAMPLER=sm-guard`). With `split_merge = 20`, each sweep is followed by 20
  split-merge proposals (pairs from nearest neighbours `split_near = 0.9` of the time, `split_scans = 5`
  launch scans). The split guard (`split_guard`, on by default once split-merge is on) keeps a split only if
  both parts pass build promotion's signature test: each has `sig` (5) items in `hi` (0.75) of its
  observations and at most `lo` (0.15) of the other's. A lineage with two builds, like Landfall, then stays
  one lineage. Signature items leave out the items and parts weighted below 1 (`split_guard_drop`,
  `split_guard_parts`); `split_guard = NULL` turns the guard off. Optional annealing (`anneal`,
  `anneal_temp`). The fit gains `split_merge`, proposals tried, taken and refused by the guard. Golden tests
  check the lineages and counts against the JavaScript. Fits without `split_merge` are unchanged.

* `lineage_fit()` gains `group_start`, the name-grouping switch of Paper 1's model (`groupStart` in the
  JavaScript). On by default, as before: in each slice after the first, observations that share a label are
  placed together, as a group, in the carried cluster with the best joint marginal likelihood or in a new one.
  `group_start = FALSE` places them one at a time instead, each drawn from its conditional, as unlabelled
  observations already are; the first slice still starts with one cluster per label. The minimum count for a
  label to be used was already `min_label` (default 5, as `minLabel` in the JavaScript). Golden tests check
  both settings against the JavaScript. Fits with the default are unchanged.

* `lineage_fit()` gains forward-only merges, off by default (`merge = FALSE`), as in Paper 1's model and the
  JavaScript (`mergeStep`). With `merge = TRUE`, two lineages that run side by side with close item mixes are
  tested one cluster against two after each slice and, if one wins, go on as one from the next slice. No
  observation is relabelled: `obs$lineage_raw` keeps each observation's own-slice lineage, `obs$lineage`
  follows the merges, and `merges` lists them. Name guard (`merge_names`, default `"never"`): two lineages
  that each have `merge_names_min` (10) observations in the window, mostly labelled, are never merged; a share
  from 0 to 1 merges them only if their labels overlap that much, and `NULL` turns the guard off. The test's
  other settings are arguments too (`merge_window`, `merge_min_weeks`, `merge_min_obs`, `merge_cos`,
  `merge_margin`, `merge_evidence`). Golden tests check the merges against the JavaScript. Fits without
  `merge` are unchanged.

* `lineage_fit()` gains `origin`, a date that starts a slice, so weeks can start on a chosen day (pass any
  Monday for Monday-to-Sunday weeks). The first slice is the one holding the earliest observation, so it can
  start before the data; no observation is dropped. Flux windows follow the new slice starts. The default,
  `origin = NULL`, starts the first slice on the earliest date as before, and fits are bit for bit those of
  0.4.1 (the golden tests are unchanged). `lineage_variants()` is unchanged.

# lineagedp 0.4.1

* Temporal variants are faster by default, with slightly different results: `split_scans` now defaults to
  2 (was 5), and a new argument `stop_after = 3` ends a slice's sweeps once no observation has moved for 3
  sweeps in a row. About 6 times less work. Variant recovery is unchanged within seed-to-seed noise on the
  paper's simulation and hand labels. `split_scans = 5, stop_after = 0` gives the 0.4.0 results. The
  JavaScript (`rcrpBuilds`) has the same defaults, and the golden tests were regenerated.

* Faster everywhere, with the same results: the sampler reuses lgamma values it has already computed when an
  observation leaves a cluster and is put back, or joins the cluster it was just scored against. Every
  number is still the one lgamma returns, so fits and variants are bit for bit those of 0.4.0 (the golden
  tests are unchanged). About 10% off `lineage_variants()` and `lineage_fit()`.
* `lineage_variants()` gains `cores`: the temporal method fits lineages in parallel, in forked processes
  (Unix). Each lineage is fitted alone with the same seed, so the answer does not depend on `cores`.

# lineagedp 0.4.0

* `lineage_variants()` has a new default method, `"temporal"`: each lineage is fitted by the temporal model
  itself, one level down, with a base measure centred on the lineage's previous-slice item mix and
  split-merge moves (Jain and Neal 2004). A lineage that only drifts stays one variant. It matches the paper's
  JavaScript (`rcrpBuilds`) exactly for the same seed. The earlier pass is `method = "pooled"`.
* New arguments of `lineage_variants()`: `method`, `date`, `base`, `split_merge`, `split_near`,
  `split_scans`, `slice_days`, `half_life`, `beta` and `min_mass`. `carry` and `evidence` now default by
  method (500 and 0.35 temporal, 50 and 0.25 pooled, as before).
* `promote_variants()` also takes a fit, and then runs the pooled pass first, as the JavaScript does. A new
  `seed` argument seeds that pass.
* `lineage_fit()` results are unchanged.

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
