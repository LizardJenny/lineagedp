#' Fit the temporal Dirichlet process mixture
#'
#' Groups dated observations into clusters, one time slice at a time, and
#' carries each cluster forward from slice to slice so that it keeps its
#' identity. A cluster followed through time is a *lineage*: it can drift, split
#' off from another lineage, appear, or die out.
#'
#' @section Data:
#' An observation is a set of counted items with a date. In a card game it is a
#' decklist and its cards; in a survey, a respondent and the issues they name or
#' take a position on; in malware analysis, a sample and its features; for
#' software, a project and its dependencies.
#'
#' `data` is in long form, one row per item of each observation. Items can
#' optionally be split into *parts*, such as a deck's main deck and sideboard,
#' or a project's runtime and development dependencies. The same item in two
#' parts is treated as two different items, and each part can get its own weight
#' through `part_weights`.
#'
#' @section The model:
#' Time is cut into slices of `slice_days` days, starting on the first date in
#' the data, or lined up with `origin` if given. Within a slice the observations
#' are clustered by a Dirichlet process mixture of Dirichlet-multinomials,
#' fitted by Gibbs sampling. What links the slices is the prior: each cluster's
#' item counts from earlier slices are decayed (half-life `half_life` days),
#' rescaled to a fixed total of `carry` weighted copies, and used as that
#' cluster's prior in the next slice. Its number of observations, decayed the
#' same way, is its prior weight in the Chinese restaurant process. A cluster
#' whose decayed weight falls below `min_mass` is closed for good.
#'
#' Rescaling the carried counts to a fixed total, rather than letting them
#' decay, is the main design choice. It makes a lineage's item mix equally firm
#' whether it has 5 or 500 observations behind it, so a big lineage cannot
#' absorb everything near it and a small one is not forgotten after a quiet
#' week.
#'
#' @section Forward smoothing:
#' Each lineage's item mix is smoothed by `beta` per item, and its label mix by
#' `label_beta` per label. With `smoothing = "forward"` (the default), a slice
#' counts only the items and labels seen so far: the items of the observations
#' in it and in earlier slices, and the labels whose running count has reached
#' `min_label` by then (an observation whose label reaches `min_label` only
#' later is unlabelled in its slice). So no slice depends on later data: a fit
#' of the first weeks is the start of a fit of a longer period, bit for bit, and
#' [lineage_update()] can continue a fit exactly. Held-out `ahead` scores, too,
#' then use nothing from later slices. The default strength of the label
#' accuracy prior (`label_beta` per label) and the default mass of a card pool
#' (`beta` per item in the pool) follow the labels and items seen so far in the
#' same way.
#'
#' With `smoothing = "all"`, every slice is smoothed over all the data's items
#' and labels, as in the paper's JavaScript, which it reproduces to the last
#' draw with `dormant_half_life = Inf` and `rng = "mulberry32"`. An item first
#' seen late in the data then changes the earlier slices a little, so such a fit
#' cannot be continued. The two give the same fit when every item and label is
#' seen in the first slice.
#'
#' @section Weights:
#' All domain knowledge enters through weights; with none, every copy of every
#' item counts 1. `item_weights` lowers (or raises) the weight of named items.
#' Use it for items found in most observations whatever their lineage, which
#' otherwise dominate the counts without telling lineages apart: lands in a card
#' game, or a near-universal dependency. `part_weights` does the same for parts.
#' The paper's setup for a card game is `item_weights = setNames(rep(0.3,
#' length(lands)), lands)` and `part_weights = c(side = 0.55)`.
#'
#' `obs_weights` weights whole observations, such as survey weights for
#' respondents. An observation of weight `w` counts as `w` identical
#' observations: in its lineage's size (the Chinese restaurant process), in its
#' lineage's item mix and what that carries forward, and when it is placed (its
#' items are scored as `w` copies, the weighted pseudo-likelihood used for
#' survey data). Weights are rescaled to average 1 among the fitted observations
#' of each slice, so a slice weighs as much as its number of observations and
#' `alpha`, `carry` and `min_mass` keep their meaning; only relative weights
#' within a slice matter. Labels are not weighted: a respondent's label counts
#' once whatever its weight. Held-out observations are scored unweighted. With
#' weights, `obs`, `clusters` and [lineages()] get a `weight` column and
#' [lineage_shares()] gives weighted shares. Without `obs_weights`, or with all
#' weights equal, the fit is the same as without, bit for bit.
#'
#' @section Labels:
#' Observations often come with an external label that is right most of the
#' time: a community deck name, an antivirus family name. With `label`, the
#' label is modelled as a second, noisy observation of the cluster (a
#' categorical with Dirichlet smoothing `label_beta`, its log likelihood
#' multiplied by `label_weight`). Labels also set where the sampler starts in
#' each slice: observations that share a label are first placed together, in the
#' carried cluster that fits them best or in a new one. The Gibbs sweeps can
#' then move any of them. With `group_start = FALSE`, every slice after the
#' first places its observations one at a time instead, each drawn from its
#' conditional given the clusters so far (the first slice still starts with one
#' cluster per label). One observation rarely outweighs a large carried cluster,
#' so this seldom opens a lineage for a new deck in its first week; it is there
#' to measure what the grouped placement adds.
#'
#' @section Label accuracy:
#' The flat name prior (`label_beta`) says nothing about how often names are
#' right. If you can measure that on a calibration period with known truth (with
#' [label_accuracy()]), `label_accuracy` builds it into the prior: each lineage
#' has an *own* name, and its name mix is Dirichlet with mean `p` on the own
#' name and `(1 - p) / (L - 1)` on each of the other `L` names, and total
#' `label_strength`, which says how closely each lineage keeps to that accuracy.
#' The own name is not fixed by hand: it is a latent variable, equally likely to
#' be any name for a new lineage, summed out of the marginal, so its weight
#' follows the names a lineage collects, and a lineage that is renamed moves to
#' its new name. A single accuracy predicts a new lineage's first name with
#' probability `1 / L`, as the flat prior does. `label_accuracy` can also give
#' each name its own accuracy (a named vector, its unnamed entry the accuracy of
#' the rest); the time spent on names grows with the number of distinct
#' accuracies, so keep that small. Accuracy measured in one period may not hold
#' in another: with `label_accuracy_half_life`, the accuracy of the slice
#' starting on day `t` is pulled towards `1 / L` (names carry no information) by
#' `0.5^(|t - date| / half_life)`, from `label_accuracy_date`. At `1 / L` the
#' prior is the flat one with `label_beta = label_strength / L`. `label_weight`
#' still tempers the names' likelihood. With `label_accuracy = NULL` (the
#' default) fits are bit for bit as without it.
#'
#' @section Dormant lineages:
#' The carry holds a lineage's item mix equally firm however long it has gone
#' without observations. A lineage that goes quiet for a few slices and changes
#' meanwhile then comes back to a prior that still holds its old mix at full
#' strength, and its changed observations are more likely to open a new
#' lineage. With a finite `dormant_half_life`, the carry of a silent lineage
#' fades with the time since it was last observed, so the longer it was away,
#' the more it can have changed and still be recognised. Its carried size, and
#' so its prior weight in the Chinese restaurant process, decays with
#' `half_life` as before. Lineages observed in every slice are fitted exactly as
#' without it.
#'
#' @section Revival:
#' A lineage whose carried size decays below `min_mass` is closed for good, so
#' with the default settings a lineage that goes quiet for more than about ten
#' slices can only come back as a new lineage. With `revive > 0`, a lineage
#' with `revive_min_obs` or more observations in all (counted, whatever its
#' `obs_weights`) goes into a revival pool instead of being closed. A pooled
#' lineage has the prior weight `revive * r / R`, where its share `r` is
#' `n / (1 + d / revive_days)` for its `n` observations (weighted) and the `d`
#' days since its last one, and `R` is the sum of `r` over the pool, so the
#' total weight of coming back is `revive`, shared by size and falling with
#' the time away. Its carried item mix is kept as it was, at the carry it had faded to by
#' `dormant_half_life` when it went in, neither back to the full `carry` nor
#' fading further. Its label memory is scaled by `revive_label_weight`: at 0
#' only its items can bring it back, and at 1 its name helps as much as before
#' it went quiet. A pooled lineage that gets observations is an ordinary
#' lineage again; one away more than `revive_max_days` is closed for good, so
#' the pool does not grow without end. Pooled lineages take no part in `merge`.
#' With `revive = 0` (the default) fits are bit for bit as without it.
#'
#' @section Flux:
#' Some dates bring sudden change: a ban or a set release in a card game, an
#' election, a major framework release. Lineages then change many items at once
#' and a strong carried prior would cut them in two. For `flux_days` after each
#' of `flux_dates`, the carry is `flux_carry` instead of `carry`.
#'
#' The dates can instead be found by the fit (`flux_detect`, the prior
#' probability of a flux slice). Each slice after the first then has a hidden
#' switch: on, its carry is `flux_carry`; off, `carry`. Given the slice's
#' assignments, the switch depends only on how well the carried lineages' item
#' mixes, at each strength, explain what their observations hold in this slice
#' (their Dirichlet-multinomial marginals), so it is drawn after every sweep,
#' starting on. The slice keeps its last draw (`flux` in `slices`) and the mean
#' of the switch's conditional probability over the sweeps (`flux_p`). A run of
#' flux slices is as long as the evidence makes it; nothing is fixed like
#' `flux_days`. Held-out observations are scored ahead of their slice at
#' `carry`, since the fit cannot know a shock is coming.
#'
#' @section Merges:
#' Gibbs moves of single observations cannot join two clusters, so a lineage
#' that the sampler has cut in two that run side by side stays cut. With `merge
#' = TRUE`, after each slice the fit tests pairs of open lineages that have run
#' side by side (observations in the same `merge_min_weeks` of the last
#' `merge_window` slices, at least `merge_min_obs` each) and whose mean item
#' counts have cosine `merge_cos` or more. On those observations it compares one
#' cluster against two with the model's own terms (the partition prior, the item
#' marginal with copies scaled by `merge_evidence`, and the label marginal); if
#' one cluster wins by more than `merge_margin` on the log scale, the smaller
#' lineage goes on as part of the bigger from the next slice. Merges are forward
#' only: no observation is relabelled, and `lineage_raw` in `obs` keeps each
#' observation's lineage from its own slice, while `lineage` follows the merges.
#' Name guard: two lineages that both have `merge_names_min` observations in the
#' window, most of them labelled, are never merged (`merge_names = "never"`), or
#' only if their label shares overlap by at least `merge_names` (a number from 0
#' to 1); `merge_names = NULL` turns the guard off. Labels say whether two big,
#' named lineages are one deck, and without the guard lineages that share a
#' large common core (as Pokemon decks share trainer cards) can merge across
#' decks.
#'
#' @section Changing item sets:
#' If the items that can be observed change over time (a survey that adds and
#' drops questions), the carried mix of every lineage misses the new items, and
#' a lineage fits the observations of a slice with new items worse than a newly
#' opened one does. `carry_items = "asked"` rescales the carried mix over the
#' items present in each slice and gives items seen for the first time the same
#' prior in every lineage (see the argument).
#'
#' @section Split-merge:
#' Gibbs moves of single observations also rarely open a new cluster that a
#' third of a lineage moves to at once. With `split_merge` above 0, each sweep
#' is followed by that many split-merge proposals within the slice (Jain and
#' Neal 2004, with a restricted Gibbs launch of `split_scans` scans): split a
#' cluster in two, merge a cluster opened this slice into another, or reshuffle
#' two clusters' observations. A share `split_near` of the pairs is drawn from
#' each observation's 10 nearest observations in the slice. Finding those
#' neighbours compares every pair of observations in the slice, which dominates
#' a large one-slice fit. `options(lineagedp.threads = k)` spreads it over `k`
#' threads (default 1); the neighbours, and so the fit, are the same for any
#' `k`. Paper 1 reports the plain Gibbs fit and uses guarded split-merge
#' (`split_merge = 20`) as a check on it.
#'
#' Split guard: an unguarded sampler cuts a lineage with two builds into two
#' lineages whenever the likelihood prefers it. With `split_guard` (on by
#' default), a split is accepted only if both parts pass the signature test that
#' promotes a variant to a lineage: each part has `sig` or more signature items
#' held by a share `hi` or more of its observations and by at most `lo` of the
#' other part's. An observation's signature items are its distinct items with a
#' positive count, leaving out `split_guard_drop` and items in parts other than
#' `split_guard_parts`; by default the items and parts given a weight below 1
#' (lands and the sideboard in the card-game setup). `split_guard = NULL` turns
#' the guard off.
#' @section Restarts and greedy sweeps:
#' A Gibbs sampler that starts from different seeds can settle in different
#' lineages, and split-merge moves rarely undo it once a slice's big clusters
#' have formed. With `restarts` above 1, the whole fit is run that many times,
#' restart `r` from seed `seed + 100000 (r - 1)` (so restart 1 is the fit at
#' `seed`), and the run with the highest log joint, summed over slices, is kept,
#' as an EM fit of a latent class model keeps its best of several random starts.
#' Each slice's log joint is log p(items, lineages | earlier slices) at the end
#' of its sweeps: the CRP prior given the carried masses and the
#' Dirichlet-multinomial marginal of each lineage's items given its carried mix
#' (with labels, their tempered marginal too), as in the split-merge acceptance
#' ratio. It is in `slices$log_joint` of every fit. A fit with restarts costs
#' `restarts` fits; `restarts` lists every run and the one kept.
#'
#' A Gibbs sweep places every observation by a draw, so an observation that fits
#' two lineages about equally well lands in either, and two seeds disagree on it
#' even when they found the same lineages. With `greedy` above 0, each slice's
#' sampled sweeps are followed by that many greedy sweeps (iterated conditional
#' modes), which move every observation to its most probable cluster, a new one
#' included, and make no split-merge proposals. The slice then ends at a local
#' mode of its log joint, the way a latent class model reports each
#' observation's most probable class, and the next slice carries that mode. With
#' restarts, the log joints compared are then those of modes rather than of
#' single draws.
#' @section Random numbers:
#' The sampler draws from R's Mersenne Twister (Matsumoto and Nishimura 1998),
#' set from `seed` at the start of each run. It does so whatever generator the
#' session uses, and leaves the session's own random number stream as it was, so
#' a fit neither depends on nor changes the random numbers drawn around it.
#' Restarts, and fits run in parallel, are each set from their own seed, so they
#' are the same in any order and on any number of processes.
#'
#' Versions up to 0.4.1 drew from mulberry32, a small generator that repeats
#' after 2^32 draws and gives only 44% of the 32-bit values. Its fits can be
#' repeated, to the last draw, with `rng = "mulberry32"`. A seed gives different
#' fits with the two generators, as two seeds do.
#'
#' @param data A data frame with one row per item of each observation: columns
#'   `obs` (the observation's id), `item` and `count`, and optionally `part`
#'   (any labels; all one part if absent).
#' @param date The date of each observation: a `Date` or `"YYYY-MM-DD"` vector,
#'   either named by observation id or in the order the ids first appear in
#'   `data`.
#' @param label Optional external label of each observation, laid out like
#'   `date`. `NA`, `""` and labels with fewer than `min_label` observations
#'   count as no label. `NULL` fits the items alone. A list gives each
#'   observation a bag of names (a character vector each, possibly empty): every
#'   name is a further noisy observation of the cluster, scored in turn, so bags
#'   of one give exactly the single-label fit. The first kept name of a bag
#'   guides the label-guided start. In the output a bag is shown as its names
#'   joined by `"|"`.
#' @param item_weights Optional named vector: copies of each named item count
#'   this much. Items not named count 1. A weight of 0 drops the item.
#' @param part_weights Optional named vector: copies in each named part count
#'   this much. Parts not named count 1.
#' @param obs_weights Optional positive weight per observation (survey weights):
#'   named by observation id, or unnamed in the order observations first appear
#'   in `data`. See the Weights section.
#' @param carry Strength of the carried item mix as a prior, in weighted copies.
#' @param dormant_half_life Half-life, in days, of the carry of a lineage that
#'   has gone without observations: a lineage silent for the last `s` slices
#'   brings `carry * 0.5^(s * slice_days / dormant_half_life)` into the next
#'   one, and the full `carry` again once it has observations. `Inf` keeps the
#'   full carry however long a lineage is silent (the fits of lineagedp 0.4.1
#'   and earlier). See the Dormant lineages section.
#' @param revive Total prior weight, like `alpha`, of a quiet lineage coming
#'   back: 0 (the default) is off. With it, a lineage with `revive_min_obs` or
#'   more observations goes into a revival pool instead of being closed; see the
#'   Revival section.
#' @param revive_days With `revive`: days away at which a quiet lineage's share
#'   of the revival weight has halved (it falls as `1 / (1 + days /
#'   revive_days)`).
#' @param revive_max_days With `revive`: days away after which a pooled lineage
#'   is closed for good. The default, `8 * revive_days`, is where its share has
#'   fallen to a ninth; `Inf` keeps it in the pool for ever.
#' @param revive_min_obs With `revive`: the fewest observations, counted
#'   (not weighted by `obs_weights`), a lineage needs to go into the revival
#'   pool.
#' @param revive_label_weight With `revive`: the share, from 0 to 1, of its
#'   label memory a lineage keeps when it goes into the pool. 0 keeps none, so
#'   only its items can bring it back; 1 keeps it all.
#' @param flux_dates Optional dates of sudden change; see the Flux section.
#' @param flux_carry The carry in the `flux_days` days after a flux date.
#' @param flux_days Length of the weaker carry after each flux date.
#' @param flux_detect Shock detection: the prior probability that a slice is in
#'   flux, from 0 (off, the default) to below 1. With it, the fit finds its own
#'   flux slices instead of being given `flux_dates`; see the Flux section.
#'   `flux_days` is then not used.
#' @param flux_prior With `flux_detect`: optional per-slice prior probabilities
#'   of a flux slice, a named numeric vector whose names are slice start dates
#'   (`"YYYY-MM-DD"`, as in the result's `slices$from`) and whose values are in
#'   (0, 1). Slices not named keep the flat prior `flux_detect`. Meant for a
#'   prior computed outside the fit (for example from week-to-week change in the
#'   lists), so the fit still uses no dates of events.
#' @param flux_temper With `flux_detect`: a positive weight on the switch's
#'   evidence (its log Bayes factor is multiplied by this before the prior
#'   log-odds are added). 1 (the default) is the exact conditional; below 1
#'   gives the prior more say.
#' @param flux_pool With `flux_detect`: optional card pool for the switch, a
#'   data frame with columns `item`, `start` and `end` (dates): the item is in
#'   the pool from `start` up to the day before `end` (one row per window;
#'   several rows per item are allowed, for example one per set that prints it).
#'   A slice's pool is the items in it on some day of the slice; items not in
#'   `flux_pool` are always in (for example basic lands). The switch then scores
#'   each lineage on its slice's pool only: the lineage's carried mix
#'   renormalised to the pool, and a Dirichlet prior whose total mass is the
#'   same in every slice (`flux_pool_mass`), spread evenly over the pool. So a
#'   release that adds cards or a rotation that removes them does not change how
#'   much prior mass the switch weighs, and the switch no longer depends on how
#'   many cards the whole window has seen. The clustering still uses every card.
#'   Slices then also report `pool`, the slice's pool size in tokens.
#' @param flux_pool_mass With `flux_pool`: the switch's total Dirichlet prior
#'   mass in every slice. `NULL` (the default) is `beta` times the median pool
#'   size over the slices. With every item always in the pool and
#'   `flux_pool_mass` = `beta` x the token count, the switch is the default one.
#' @param half_life Half-life, in days, of a cluster's carried mass.
#' @param slice_days Length of a slice in days.
#' @param origin Optional date that starts a slice: a `Date` or `"YYYY-MM-DD"`.
#'   Slices are lined up so that one starts on `origin`, every `slice_days` days
#'   before and after it; the date can fall before, inside or after the data.
#'   The first slice is the one holding the earliest observation, so it can
#'   start before that observation and hold only a few days of data; no
#'   observation is dropped. For weeks running Monday to Sunday, pass any
#'   Monday. `NULL` (the default) starts the first slice on the earliest date.
#' @param alpha Concentration: the prior weight of a new cluster in each slice.
#' @param beta Dirichlet smoothing of a cluster's item mix.
#' @param label_weight Weight of the label as evidence (0 turns the label
#'   likelihood off, but labels still guide the starting placement).
#' @param label_beta Dirichlet smoothing of a cluster's label mix (not used with
#'   `label_accuracy`, other than to set the default `label_strength`).
#' @param label_accuracy Optional accuracy of the names (see the Label accuracy
#'   section): one share from 0 to 1, a named vector of per-name shares with one
#'   unnamed entry for all other names, or the result of [label_accuracy()].
#'   `NULL` uses the flat prior.
#' @param label_strength Total of the Dirichlet name prior with
#'   `label_accuracy`. `NULL`: the strength estimated by [label_accuracy()] if
#'   it is given, else `L * label_beta` (the flat prior's total), with `L` the
#'   labels in use (in each slice, with forward smoothing).
#' @param label_accuracy_half_life Half-life in days of the accuracy's pull
#'   towards `1 / L`, away from `label_accuracy_date`. `Inf` (the default): no
#'   drift.
#' @param label_accuracy_date The date the accuracy holds on (for example the
#'   end of the calibration period). `NULL`: the start of the first slice.
#' @param min_label A label needs at least this many observations to be used
#'   (with forward smoothing, this many so far: it is used from the slice its
#'   running count reaches `min_label`).
#' @param group_start Place each slice's observations that share a label
#'   together, as a group, before the sweeps (the default). `FALSE` places them
#'   one at a time after the first slice (see the Labels section).
#' @param min_mass A cluster whose carried mass falls below this is closed.
#' @param sweeps Gibbs sweeps per slice.
#' @param seed Seed for the sampler: a whole number from 0 to 2^31 - 1 (2^32 - 1
#'   with `rng = "mulberry32"`). The same data and seed always give the same
#'   fit.
#' @param merge Join lineages that run side by side as one (see the Merges
#'   section). Off by default.
#' @param merge_window,merge_min_weeks,merge_min_obs,merge_cos,merge_margin,merge_evidence
#'   Settings of the merge test: slices looked at, slices both lineages must
#'   share, observations each, minimum cosine, log Bayes factor margin, and the
#'   weight of each copy in the test.
#' @param merge_names,merge_names_min Name guard of the merge test: `"never"`, a
#'   label-overlap share, or `NULL` (off); and the observations in the window
#'   that make a lineage large enough for it.
#' @param split_merge Split-merge proposals after each sweep (see the
#'   Split-merge section). 0, the default, turns them off and gives the plain
#'   Gibbs fit.
#' @param split_near,split_scans Share of split-merge pairs drawn from nearest
#'   neighbours, and restricted Gibbs scans that build each proposal.
#' @param split_guard Split guard: a vector with `sig`, `hi` and `lo` (any left
#'   out take the defaults 5, 0.75 and 0.15), `TRUE` for those defaults, or
#'   `NULL` for no guard.
#' @param split_guard_parts,split_guard_drop Parts whose items the guard reads,
#'   and items it ignores. `NULL` (the defaults): the parts not given a weight
#'   below 1 in `part_weights`, and the items given a weight below 1 in
#'   `item_weights`.
#' @param carry_items Which items the carried mix covers in each slice. `"all"`
#'   (the default): every item the lineage has carried, rescaled to `carry`.
#'   `"asked"`: only the items present in the slice's fitted observations,
#'   rescaled to `carry`, and an item seen for the first time (in no earlier
#'   slice) gets the same prior in every lineage, its share of the slice's
#'   pooled mix. Use it when the item set itself changes over time, as when a
#'   survey adds and drops questions: with `"all"`, an item that appears for the
#'   first time has no carried weight in any lineage, so it counts as evidence
#'   for a new lineage, and items no longer asked keep prior weight no
#'   observation can use. The pooled mix comes from the fitted observations
#'   only, but held-out observations scored `ahead` then know which items the
#'   slice asks.
#' @param smoothing `"forward"` (the default): each slice's item and label
#'   smoothing counts only the items and labels seen so far, so no slice depends
#'   on later data and the fit can be continued with [lineage_update()].
#'   `"all"`: every slice is smoothed over the whole data's items and labels,
#'   the paper's model (see the Forward smoothing section).
#' @param verbose Print a line after each slice is fitted, to follow a long fit:
#'   the slice, its observations, the lineages used in it, the lineages still
#'   open (carried) and the time elapsed. Printing does not change the fit: a
#'   verbose fit is the same, to the last draw, as a quiet one.
#' @param greedy Greedy sweeps after the `sweeps` sampled ones in each slice
#'   (see the Restarts section). 0, the default, turns them off.
#' @param restarts Independent runs of the sampler; the one with the highest log
#'   joint is kept (see the Restarts section). 1, the default, is the single run
#'   at `seed`.
#' @param rng The sampler's random number generator: `"mersenne-twister"` (R's
#'   default generator) or `"mulberry32"` (the one of versions up to 0.4.1); see
#'   the Random numbers section of [lineage_fit()].
#' @param holdout Optional logical vector, laid out like `date`: observations to
#'   leave out of the fit and score by their log predictive probability
#'   (`heldout` in the value). Comparing these scores across settings is the way
#'   to tune `carry` and the rest without ground truth.
#'
#' @return An object of class `lineage_fit`, a list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `date`, `label`, `slice` and
#'     `lineage` (an integer id, numbered in order of first appearance; `NA` for
#'     held-out observations); with `obs_weights`, also `weight` (the weight
#'     used, rescaled within its slice).}
#'   \item{`slices`}{One row per slice: `slice`, `from` (its first day), `n`
#'     (observations fitted) and `flux` (whether the weaker carry applied); with
#'     `flux_detect`, also `flux_p` (the switch's mean conditional probability
#'     of flux over the slice's sweeps); and `log_joint`, the slice's log joint
#'     at the end of its sweeps (see the Restarts section).}
#'   \item{`clusters`}{One row per lineage and slice it has observations in:
#'     `slice`, `lineage`, `n` and `carried` (its decayed mass coming into the
#'     slice); with `obs_weights`, also `weight` (the summed weights of its `n`
#'     observations).}
#'   \item{`merges`}{With `merge = TRUE`, one row per merge: `slice` (the first
#'     slice the two go on as one), `merged` (the lineage that joined), `into`,
#'     `cos` and `log_bf`. `NULL` otherwise.}
#'   \item{`split_merge`}{With `split_merge` above 0, one row per kind of
#'     proposal (`split`, `merge`, `realloc`): `tried`, `taken`, and `guarded`
#'     (splits the guard refused). `NULL` otherwise.}
#'   \item{`splits`}{With `split_merge` above 0, one row per accepted split
#'     whose new lineage still had observations at the end of the slice:
#'     `slice`, `lineage` (the new lineage, as in `obs$lineage_raw` with merges,
#'     `obs$lineage` without) and `parent` (the lineage it was split from; `NA`
#'     if that cluster kept no observations). `NULL` otherwise. Without
#'     split-merge the sampler never splits a lineage: every new lineage is
#'     opened from the base measure, with no parent.}
#'   \item{`closed`}{One row per lineage closed for good, so that it can no
#'     longer come back as itself: `slice` (the slice at whose end it was
#'     closed), `lineage` (as in `obs$lineage_raw` with merges, `obs$lineage`
#'     without) and `reason`: `"faded"` (its carried size fell below `min_mass`
#'     and it did not go into the revival pool) or `"expired"` (away from the
#'     pool longer than `revive_max_days`). Merged lineages are in `merges`
#'     instead. [lineage_events()] dates deaths by it.}
#'   \item{`restarts`}{With `restarts` above 1, one row per run: `restart`,
#'     `seed`, `log_joint` (summed over slices) and `chosen`. `NULL` otherwise.}
#'   \item{`runs`}{With `restarts` above 1, every run's fit, for
#'   [lineage_update()] to continue them all.}
#'   \item{`heldout`}{With `holdout`, one row per held-out observation: `obs`,
#'     and its log predictive probability `ahead` (before its slice is fitted,
#'     as a forecast) and `within` (after).}
#'   \item{`params`}{The settings, the labels used, the vocabulary size and the
#'   per-slice decay.}
#'   \item{`state`}{The state the sampler ended in, for [lineage_update()] to
#'     continue the fit with later observations and for [predict.lineage_fit()]:
#'     the lineages still open with their carried item and label counts, the
#'     random number generator's state and the vocabulary. Keeping it changes no
#'     result.} }
#'
#' @seealso [lineage_update()] to add later observations to a fit, [lineages()]
#'   and [lineage_shares()] to summarise a fit, [plot.lineage_fit()] to draw it,
#'   [lineage_seeds()] to check it against other seeds, [lineage_variants()] to
#'   split lineages into variants, [simulate_lineages()] for test data.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' fit <- lineage_fit(sim$data, date = sim$info$date, label = sim$info$label)
#' fit
#'
#' # The simulated data comes with weights in the card-game style (low-weight
#' # items, a secondary part):
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' lineages(fit)
#' @export
lineage_fit <- function(
  data,
  date,
  label = NULL,
  item_weights = NULL,
  part_weights = NULL,
  obs_weights = NULL,
  carry = 500,
  dormant_half_life = 14,
  revive = 0,
  revive_days = 84,
  revive_max_days = 8 * revive_days,
  revive_min_obs = 5,
  revive_label_weight = 0.5,
  flux_dates = NULL,
  flux_carry = 300,
  flux_days = 21,
  flux_detect = 0,
  flux_prior = NULL,
  flux_temper = 1,
  flux_pool = NULL,
  flux_pool_mass = NULL,
  half_life = 7,
  slice_days = 7,
  origin = NULL,
  alpha = 3,
  beta = 0.03,
  label_weight = 1,
  label_beta = 0.5,
  label_accuracy = NULL,
  label_strength = NULL,
  label_accuracy_half_life = Inf,
  label_accuracy_date = NULL,
  min_label = 5,
  group_start = TRUE,
  min_mass = 0.05,
  sweeps = 30,
  greedy = 0,
  seed = 1,
  restarts = 1,
  holdout = NULL,
  merge = FALSE,
  merge_window = 3,
  merge_min_weeks = 2,
  merge_min_obs = 3,
  merge_cos = 0.8,
  merge_margin = 0,
  merge_evidence = 0.5,
  merge_names = "never",
  merge_names_min = 10,
  split_merge = 0,
  split_near = 0.9,
  split_scans = 5,
  split_guard = TRUE,
  split_guard_parts = NULL,
  split_guard_drop = NULL,
  carry_items = c("all", "asked"),
  smoothing = c("forward", "all"),
  verbose = FALSE,
  rng = c("mersenne-twister", "mulberry32")
) {
  rng <- match.arg(rng)
  if (
    !(is.numeric(restarts) &&
      length(restarts) == 1 &&
      is.finite(restarts) &&
      restarts >= 1 &&
      restarts == round(restarts))
  ) {
    stop("`restarts` must be a whole number, 1 or more", call. = FALSE)
  }
  warn_unknown_weights(data, item_weights, part_weights)
  # The last restart's seed is checked up front, rather than fail after the
  # earlier runs have taken their time.
  check_seed(seed, rng, restarts)
  run <- function(s) {
    fit_temporal(
      data = data,
      date = date,
      label = label,
      item_weights = item_weights,
      part_weights = part_weights,
      obs_weights = obs_weights,
      carry = carry,
      dormant_half_life = dormant_half_life,
      revive = revive,
      revive_days = revive_days,
      revive_max_days = revive_max_days,
      revive_min_obs = revive_min_obs,
      revive_label_weight = revive_label_weight,
      flux_dates = flux_dates,
      flux_carry = flux_carry,
      flux_days = flux_days,
      flux_detect = flux_detect,
      flux_prior = flux_prior,
      flux_temper = flux_temper,
      flux_pool = flux_pool,
      flux_pool_mass = flux_pool_mass,
      half_life = half_life,
      slice_days = slice_days,
      origin = origin,
      alpha = alpha,
      beta = beta,
      label_weight = label_weight,
      label_beta = label_beta,
      label_accuracy = label_accuracy,
      label_strength = label_strength,
      label_accuracy_half_life = label_accuracy_half_life,
      label_accuracy_date = label_accuracy_date,
      min_label = min_label,
      group_start = group_start,
      min_mass = min_mass,
      sweeps = sweeps,
      greedy = greedy,
      seed = s,
      holdout = holdout,
      merge = merge,
      merge_window = merge_window,
      merge_min_weeks = merge_min_weeks,
      merge_min_obs = merge_min_obs,
      merge_cos = merge_cos,
      merge_margin = merge_margin,
      merge_evidence = merge_evidence,
      merge_names = merge_names,
      merge_names_min = merge_names_min,
      split_merge = split_merge,
      split_near = split_near,
      split_scans = split_scans,
      split_guard = split_guard,
      split_guard_parts = split_guard_parts,
      split_guard_drop = split_guard_drop,
      carry_items = carry_items,
      smoothing = smoothing,
      verbose = verbose,
      rng = rng
    )
  }
  if (restarts == 1) {
    return(run(seed))
  }
  # The fit with the highest log joint (summed over slices) is kept.
  seeds <- restart_seeds(seed, restarts)
  runs <- lapply(seq_len(restarts), function(r) {
    if (verbose) {
      message(sprintf("restart %d/%d (seed %s)", r, restarts, format(seeds[r])))
    }
    run(seeds[r])
  })
  pick_restart(runs, seeds, seed, restarts)
}

# Keep the run with the highest log joint, summed over slices (the first of
# equal ones). Each run's fit is kept in `runs` (with its state), so that
# lineage_update() can continue every run and pick again over all the slices, as
# one fit of all the data with restarts would.
pick_restart <- function(runs, seeds, seed, restarts = length(runs)) {
  lj <- vapply(runs, function(f) sum(f$slices$log_joint), 0)
  chosen <- which.max(lj)
  best <- runs[[chosen]]
  best$restarts <- data.frame(
    restart = seq_along(runs),
    seed = seeds,
    log_joint = lj,
    chosen = seq_along(runs) == chosen
  )
  best$params$seed <- seed
  best$params$restarts <- restarts
  if (!is.null(best$state)) {
    best$runs <- runs
  }
  best
}

# The sampler behind lineage_fit() and lineage_baseline(). `rho` adds the
# decayed carried counts on top of the carried mix rescaled to `carry` (the
# JavaScript's `rho`): with carry = 0 and rho = 1 it is the plain recurrent CRP
# of lineage_baseline(method = "rcrp"). lineage_fit() always passes rho = 0.
fit_temporal <- function(
  data,
  date,
  label = NULL,
  item_weights = NULL,
  part_weights = NULL,
  obs_weights = NULL,
  carry = 500,
  dormant_half_life = Inf,
  revive = 0,
  revive_days = 84,
  revive_max_days = 8 * revive_days,
  revive_min_obs = 5,
  revive_label_weight = 0.5,
  flux_dates = NULL,
  flux_carry = 300,
  flux_days = 21,
  flux_detect = 0,
  flux_prior = NULL,
  flux_temper = 1,
  flux_pool = NULL,
  flux_pool_mass = NULL,
  half_life = 7,
  slice_days = 7,
  origin = NULL,
  alpha = 3,
  beta = 0.03,
  label_weight = 1,
  label_beta = 0.5,
  label_accuracy = NULL,
  label_strength = NULL,
  label_accuracy_half_life = Inf,
  label_accuracy_date = NULL,
  min_label = 5,
  group_start = TRUE,
  min_mass = 0.05,
  sweeps = 30,
  greedy = 0,
  seed = 1,
  holdout = NULL,
  merge = FALSE,
  merge_window = 3,
  merge_min_weeks = 2,
  merge_min_obs = 3,
  merge_cos = 0.8,
  merge_margin = 0,
  merge_evidence = 0.5,
  merge_names = "never",
  merge_names_min = 10,
  split_merge = 0,
  split_near = 0.9,
  split_scans = 5,
  split_guard = TRUE,
  split_guard_parts = NULL,
  split_guard_drop = NULL,
  rho = 0,
  carry_items = c("all", "asked"),
  verbose = FALSE,
  smoothing = c("forward", "all"),
  previous = NULL,
  keep_state = TRUE,
  rng = "mersenne-twister"
) {
  # The model's settings as given, for lineage_update() to continue the fit
  # with.
  model_args <- mget(setdiff(
    names(formals(sys.function())),
    c(
      "data",
      "date",
      "label",
      "obs_weights",
      "holdout",
      "verbose",
      "previous",
      "keep_state"
    )
  ))
  # previous: a fit to continue (lineage_update()); its state says where it
  # stopped.
  res <- if (is.null(previous)) NULL else previous$state

  # ---- Check the arguments --------------------------------------------------
  check_fit_data(data)
  carry_items <- match.arg(carry_items)
  smoothing <- match.arg(smoothing)
  forward <- smoothing == "forward"
  stop_unless(
    is.null(res) || forward,
    "lineage_update() needs a fit with smoothing = \"forward\": with \"all\", ",
    "the later data changes the earlier slices, so the fit cannot be ",
    "continued. Refit with all the data."
  )
  check_carry_settings(carry_items, rho, carry, flux_carry, flux_detect)
  check_positive(c(
    if (rho == 0) list(carry = carry, flux_carry = flux_carry),
    list(
      flux_days = flux_days,
      half_life = half_life,
      slice_days = slice_days,
      alpha = alpha,
      beta = beta,
      label_beta = label_beta,
      min_mass = min_mass
    )
  ))
  stop_unless(is_whole(sweeps) && sweeps >= 0, "`sweeps` must be a count")
  stop_unless(
    is.numeric(dormant_half_life) &&
      length(dormant_half_life) == 1 &&
      !is.na(dormant_half_life) &&
      dormant_half_life > 0,
    "`dormant_half_life` must be one positive number (Inf: off)"
  )
  check_revival_settings(
    revive,
    revive_days,
    revive_max_days,
    revive_min_obs,
    revive_label_weight
  )
  check_flux_settings(
    flux_detect,
    flux_temper,
    flux_pool,
    flux_pool_mass,
    flux_prior,
    flux_dates
  )
  check_seed(seed, rng)
  stop_unless(is_flag(merge), "`merge` must be TRUE or FALSE")
  stop_unless(is_flag(group_start), "`group_start` must be TRUE or FALSE")
  names_guard <- check_merge_settings(
    list(
      merge_window = merge_window,
      merge_min_weeks = merge_min_weeks,
      merge_min_obs = merge_min_obs,
      merge_names_min = merge_names_min
    ),
    list(
      merge_cos = merge_cos,
      merge_margin = merge_margin,
      merge_evidence = merge_evidence
    ),
    merge_names
  )
  check_split_settings(
    list(split_merge = split_merge, split_scans = split_scans, greedy = greedy),
    split_near
  )
  guard <- check_split_guard(split_guard)
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  # once: as.character() of integer ids is slow on a million rows
  obs_chr <- as.character(data$obs)
  ids <- unique(obs_chr)
  n <- length(ids)
  if (n == 0) {
    stop("`data` has no rows", call. = FALSE)
  }

  # ---- One value per observation --------------------------------------------
  dates <- obs_dates(date, ids)
  # A list gives each observation a bag of names (several noisy observations of
  # its cluster); a vector gives it one name or none.
  multi <- is.list(label)
  if (multi) {
    bags <- obs_label_bags(label, ids)
    labs <- vapply(bags, paste, "", collapse = "|")
  } else {
    labs <- obs_labels(label, ids)
  }
  held <- obs_holdout(holdout, ids)
  flux_day <- flux_dates_as_days(flux_dates)
  t0 <- first_slice_day(dates, ids, res, origin, slice_days)
  if (is.null(res) && !is.null(origin)) {
    origin <- as.Date(origin_day(origin), origin = "1970-01-01")
  }
  flux_logodds <- flux_prior_logodds(
    flux_prior,
    flux_detect,
    dates,
    t0,
    slice_days
  )

  # ---- Labels ---------------------------------------------------------------
  obs_slice <- floor((as.numeric(dates) - t0) / slice_days)
  labels <- label_codes(
    if (multi) bags else NULL,
    labs,
    obs_slice,
    forward,
    res,
    min_label
  )
  labels_used <- labels$used
  label_counts <- labels$counts
  lab_from <- labels$from
  lab_at <- labels$at
  y <- labels$y

  # Forward smoothing numbers the tokens by the slice they first appear in (then
  # by row), so that the tokens of later slices come after those of earlier ones
  # whatever the order of the rows. Rows of one observation keep their order.
  if (forward) {
    row_slice <- obs_slice[match(obs_chr, ids)]
    ord <- order(row_slice, seq_len(nrow(data)), method = "radix")
    # Rows already in order (as when every row is in one slice) need no copy of
    # the data.
    if (is.unsorted(ord)) {
      data <- data[ord, , drop = FALSE]
      obs_chr <- obs_chr[ord]
    }
  }
  row_i <- match(obs_chr, ids)

  # ---- One value per row ----------------------------------------------------
  part <- row_parts(data)
  item <- as.character(data$item)
  count <- as.numeric(data$count)
  check_rows(part, item, count)
  x <- count *
    lookup_weight(part, part_weights) *
    lookup_weight(item, item_weights) # row_weights(), from part and item
  if (!any(x > 0)) {
    stop(
      "every row of `data` has weight 0: check `count`, `item_weights` and ",
      "`part_weights`",
      call. = FALSE
    )
  }

  # Observation weights, rescaled to average 1 among each slice's fitted
  # observations. The rows of a fitted observation are scaled by its weight (it
  # counts as that many copies); held-out rows are not. Without weights nothing
  # here runs, so x is untouched.
  w_obs <- NULL
  if (
    !is.null(res) && isTRUE(previous$params$obs_weights) && is.null(obs_weights)
  ) {
    stop(
      "`fit` was fitted with `obs_weights`: give `obs_weights` for the new ",
      "observations too",
      call. = FALSE
    )
  }
  if (!is.null(obs_weights)) {
    w_obs <- per_obs(obs_weights, ids, "obs_weights")
    if (!(is.numeric(w_obs) && all(is.finite(w_obs)) && all(w_obs > 0))) {
      stop("`obs_weights` must be positive numbers", call. = FALSE)
    }
    w_obs <- rescale_obs_weights(
      as.numeric(w_obs),
      floor((as.numeric(dates) - t0) / slice_days),
      if (length(held)) !held else rep(TRUE, n)
    )
    fit_row <- if (length(held)) !held[row_i] else rep(TRUE, length(row_i))
    x[fit_row] <- x[fit_row] * w_obs[row_i[fit_row]]
  }

  # The sampler only needs to know which rows are the same token, so part and
  # item are pasted with a separator that will not occur in either.
  token <- paste(part, item, sep = "\r")

  # Signature items for the split guard, only needed when the guard can act.
  sig <- list(obs = integer(0), item = integer(0))
  if (split_merge > 0 && !is.null(guard)) {
    sig <- guard_signatures(
      part,
      item,
      count,
      row_i,
      part_weights,
      item_weights,
      split_guard_parts,
      split_guard_drop
    )
  }

  # Label-accuracy prior: one accuracy per label used, its strength, and the day
  # it holds on.
  acc <- accuracy_prior(
    label_accuracy,
    labels_used,
    label_strength,
    label_beta,
    forward = forward,
    label_accuracy_half_life,
    label_accuracy_date,
    t0
  )
  # Forward fits with the default strength (label_beta per name): the sampler
  # sets it slice by slice, per name in use, as a strength from the whole data's
  # names would depend on later data.
  acc_per_name <- forward &&
    !is.null(label_accuracy) &&
    is.null(label_strength) &&
    !(inherits(label_accuracy, "label_accuracy") &&
      !is.null(label_accuracy$strength))

  # ---- Fit ------------------------------------------------------------------
  # Card pool for the flux switch, per slice.
  pool <- list(ptr = integer(0), idx = integer(0), mass = NA_real_)
  if (!is.null(flux_pool)) {
    pool <- flux_card_pool(
      flux_pool,
      flux_pool_mass,
      token[x > 0],
      res,
      dates,
      t0,
      slice_days,
      forward,
      beta
    )
  }

  # A continued fit goes on from the state the generator ended in.
  rng_start <- if (is.null(res)) seed else res$sampler$rng
  out <- with_sampler_rng(rng, rng_start, {
    out <- dp_temporal_cpp(
      row_obs = row_i - 1L,
      row_key = token,
      row_x = x,
      n_in = n,
      y = as.integer(y),
      L = length(labels_used),
      day = as.numeric(dates),
      held_in = held,
      flux_day = flux_day,
      alpha = alpha,
      beta = beta,
      label_beta = label_beta,
      label_weight = label_weight,
      slice_days = slice_days,
      half_life = half_life,
      tight = carry,
      flux_tight = flux_carry,
      quiet = list(
        dormant_half_life = dormant_half_life,
        revive = revive,
        revive_days = revive_days,
        revive_max_days = revive_max_days,
        revive_min_obs = revive_min_obs,
        revive_label_weight = revive_label_weight
      ),
      flux_days = flux_days,
      min_mass = min_mass,
      sweeps = as.integer(sweeps),
      greedy = as.integer(greedy),
      mulberry_seed = mulberry_seed(rng, seed),
      base_strength = 0,
      split_merge = as.integer(split_merge),
      sm_scans = as.integer(split_scans),
      sm_near = split_near,
      stop_after = 0L,
      t0_in = t0,
      merge = as.integer(merge),
      merge_window = as.integer(merge_window),
      merge_min_weeks = as.integer(merge_min_weeks),
      merge_min_lists = as.integer(merge_min_obs),
      merge_cos = merge_cos,
      merge_margin = merge_margin,
      merge_evidence = merge_evidence,
      merge_names = names_guard,
      merge_names_min_lists = as.integer(merge_names_min),
      sig_obs = as.integer(sig$obs),
      sig_item = as.integer(sig$item),
      guard = as.integer(!is.null(guard)),
      guard_sig = if (is.null(guard)) 5L else as.integer(guard[["sig"]]),
      guard_hi = if (is.null(guard)) 0.75 else guard[["hi"]],
      guard_lo = if (is.null(guard)) 0.15 else guard[["lo"]],
      group_start = as.integer(group_start),
      lab_ptr = as.integer(labels$ptr),
      lab_idx = as.integer(labels$idx),
      acc_p = acc$p,
      # Forward with the default strength (label_beta per name): per name in use,
      # set slice by slice.
      acc_c_in = if (acc_per_name) -label_beta else acc$strength,
      acc_half = acc$half_life,
      acc_day = acc$day,
      rho = rho,
      flux_detect = flux_detect,
      flux_logodds = flux_logodds,
      flux_temper = flux_temper,
      pool_ptr = pool$ptr,
      pool_idx = pool$idx,
      pool_mass = pool$mass,
      obs_w = if (is.null(w_obs)) numeric(0) else w_obs,
      carry_asked = as.integer(carry_items == "asked"),
      verbose = as.integer(isTRUE(verbose)),
      resume_in = if (is.null(res)) NULL else res$sampler,
      keep_state = as.integer(isTRUE(keep_state)),
      forward = as.integer(forward),
      lab_from = as.integer(lab_from)
    )
    if (!is.null(out$state) && rng == "mersenne-twister") {
      out$state$rng <- sampler_rng_state()
    }
    out
  })
  # Ghost observations (see the sampler) follow the n given; only those n are
  # reported.
  out$z <- out$z[seq_len(n)]
  out$slice <- out$slice[seq_len(n)]
  out$ahead <- out$ahead[seq_len(n)]
  out$within <- out$within[seq_len(n)]

  # ---- Tidy the output ------------------------------------------------------
  # The sampler's cluster ids are internal. Renumber lineages 1, 2, ... in the
  # order they first appear (by slice, then by the observations' order), so ids
  # are stable and readable. A continued fit keeps the earlier fit's numbers and
  # goes on from them, as one fit of all the observations would.
  z <- out$z
  z[z < 0] <- NA_integer_ # held out
  first_seen <- unique(c(
    if (!is.null(res)) res$first_seen,
    z[order(out$slice)]
  ))
  first_seen <- first_seen[!is.na(first_seen)]
  z_raw <- match(z, first_seen)
  cluster_id <- match(out$cl_id, first_seen)

  # Merges: follow each merged lineage to the one it joined (chains included).
  # Every lineage merged had observations, so its id is in first_seen. A
  # continued fit's merges follow the earlier fit's (and the merges pending at
  # its end), and they apply to the earlier observations too.
  merge_table <- NULL
  z <- z_raw
  pending <- NULL
  if (merge) {
    merges <- follow_merges(out, first_seen, z_raw, res, previous)
    merge_table <- merges$table
    z <- merges$z
    pending <- merges$pending
  }

  n_slices <- length(out$slice_n)
  first_day <- as.Date(out$t0, origin = "1970-01-01")
  # A continued fit reports only the slices it fitted here, then adds them to
  # the earlier fit's.
  new_slices <- seq(
    if (is.null(res)) 1L else res$sampler$start + 1L,
    length.out = n_slices -
      (if (is.null(res)) 0L else res$sampler$start)
  )

  obs_table <- data.frame(
    obs = ids,
    date = dates,
    label = if (is.null(label)) NA_character_ else labs,
    slice = out$slice + 1L,
    lineage = z,
    stringsAsFactors = FALSE
  )
  if (merge) {
    obs_table$lineage_raw <- z_raw
  }
  if (!is.null(w_obs)) {
    obs_table$weight <- w_obs
  }
  slice_table <- data.frame(
    slice = new_slices,
    from = first_day + (new_slices - 1) * slice_days,
    n = out$slice_n[new_slices],
    flux = out$flux[new_slices],
    log_joint = out$log_joint[new_slices]
  )
  if (flux_detect > 0) {
    slice_table$flux_p <- out$flux_p[new_slices]
    slice_table$flux_lbf <- out$flux_lbf[new_slices]
    if (!is.null(flux_pool)) slice_table$pool <- out$flux_pool_n[new_slices]
  }
  cluster_table <- data.frame(
    slice = out$cl_slice + 1L,
    lineage = cluster_id,
    n = out$cl_n,
    carried = out$cl_carried
  )
  if (!is.null(w_obs)) {
    cluster_table$weight <- out$cl_w
  }
  # Lineages closed for good, by the slice they were closed at the end of:
  # "faded" when their carried size fell below min_mass outside the revival
  # pool, "expired" when they were away from the pool longer than
  # revive_max_days. lineage_events() dates deaths by them. Merged lineages are
  # in the merges instead. Clusters that never held an observation (spares of
  # the split-merge moves) are left out.
  closed_table <- data.frame(
    slice = out$closed$slice + 1L,
    lineage = match(out$closed$id, first_seen),
    reason = c("faded", "expired")[out$closed$why + 1L],
    stringsAsFactors = FALSE
  )
  closed_table <- closed_table[!is.na(closed_table$lineage), , drop = FALSE]
  rownames(closed_table) <- NULL
  sm_table <- NULL
  split_table <- NULL
  if (split_merge > 0) {
    # Accepted splits whose new lineage kept observations to the end of its
    # slice. A split can be undone within the slice, by a merge move or by Gibbs
    # moves, and then it isn't listed.
    split_table <- data.frame(
      slice = out$splits$slice + 1L,
      lineage = match(out$splits$into, first_seen),
      parent = match(out$splits$from, first_seen)
    )
    sm_table <- data.frame(
      move = c("split", "merge", "realloc"),
      tried = out$split_merge$tried,
      taken = out$split_merge$taken,
      guarded = c(out$split_merge$guarded, 0L, 0L),
      stringsAsFactors = FALSE
    )
  }
  heldout_table <- NULL
  if (!is.null(holdout)) {
    heldout_table <- data.frame(
      obs = ids[held],
      ahead = out$ahead[held],
      within = out$within[held],
      stringsAsFactors = FALSE
    )
  }

  params <- list(
    carry = carry,
    dormant_half_life = dormant_half_life,
    revive = revive,
    revive_days = revive_days,
    revive_max_days = revive_max_days,
    revive_min_obs = revive_min_obs,
    revive_label_weight = revive_label_weight,
    flux_dates = if (is.null(flux_dates)) NULL else as.Date(flux_dates),
    flux_carry = flux_carry,
    flux_days = flux_days,
    flux_detect = flux_detect,
    flux_prior = flux_prior,
    flux_temper = flux_temper,
    flux_pool = flux_pool,
    flux_pool_mass = flux_pool_mass,
    half_life = half_life,
    slice_days = slice_days,
    origin = origin,
    alpha = alpha,
    beta = beta,
    label_weight = label_weight,
    label_beta = label_beta,
    label_accuracy = if (length(acc$p)) {
      list(
        accuracy = stats::setNames(acc$p, labels_used),
        strength = if (acc_per_name) {
          label_beta * length(labels_used)
        } else {
          acc$strength
        },
        half_life = label_accuracy_half_life,
        date = as.Date(acc$day, origin = "1970-01-01")
      )
    },
    min_label = min_label,
    # each observation given a bag of names (label as a list)
    label_bags = multi,
    group_start = group_start,
    item_weights = item_weights,
    part_weights = part_weights,
    obs_weights = !is.null(w_obs),
    min_mass = min_mass,
    sweeps = sweeps,
    greedy = greedy,
    seed = seed,
    rng = rng,
    merge = merge,
    merge_settings = if (merge) {
      list(
        window = merge_window,
        min_weeks = merge_min_weeks,
        min_obs = merge_min_obs,
        cos = merge_cos,
        margin = merge_margin,
        evidence = merge_evidence,
        names = merge_names,
        names_min = merge_names_min
      )
    },
    split_merge = split_merge,
    split_settings = if (split_merge > 0) {
      list(
        near = split_near,
        scans = split_scans,
        guard = guard,
        guard_parts = split_guard_parts,
        guard_drop = split_guard_drop
      )
    },
    labels_used = labels_used,
    vocabulary = out$V,
    delta = out$delta,
    rho = rho,
    smoothing = smoothing
  )

  # What lineage_update() needs to go on from the last slice: the sampler's
  # state (see dp_temporal_cpp), the internal ids of the lineages in order, the
  # label counts so far, and the settings.
  state <- NULL
  if (!is.null(out$state)) {
    sampler <- out$state
    sampler$pending_merges <- NULL
    state <- list(
      sampler = sampler,
      t0 = out$t0,
      first_seen = first_seen,
      labels_used = labels_used,
      label_counts = label_counts,
      lab_from = lab_from,
      lab_at = lab_at,
      pending_merges = pending,
      model_args = model_args
    )
  }

  fit <- structure(
    list(
      obs = obs_table,
      slices = slice_table,
      clusters = cluster_table,
      heldout = heldout_table,
      merges = merge_table,
      split_merge = sm_table,
      splits = split_table,
      closed = closed_table,
      params = params
    ),
    class = "lineage_fit"
  )
  if (!is.null(previous)) {
    fit <- join_fits(previous, fit)
  }
  fit$state <- state
  fit
}

# A continued fit (lineage_update()): the earlier fit's tables with the new
# observations' rows added. `new` already holds the merges of both (and its
# lineage ids follow on from the earlier fit's).
join_fits <- function(old, new) {
  out <- new
  obs_old <- old$obs
  # Observation weights given from this update on: the earlier observations
  # counted 1 each.
  if (isTRUE(new$params$obs_weights) && !isTRUE(old$params$obs_weights)) {
    obs_old$weight <- 1
    old$clusters$weight <- as.numeric(old$clusters$n)
  }
  if (!is.null(new$merges)) {
    # Merges in the new slices can rename earlier observations' lineages, as in
    # one fit of everything.
    alias <- seq_len(max(
      c(obs_old$lineage_raw, new$obs$lineage_raw, new$merges$into),
      na.rm = TRUE
    ))
    for (m in seq_len(nrow(new$merges))) {
      alias[alias == new$merges$merged[m]] <- new$merges$into[m]
    }
    obs_old$lineage <- alias[obs_old$lineage_raw]
  }
  out$obs <- rbind(obs_old, new$obs)
  # A fit saved before closures were recorded has none for its slices, so the
  # joined fit has no table (lineage_events() then dates deaths by the last
  # slice seen).
  out$closed <- if (is.null(old$closed)) NULL else rbind(old$closed, new$closed)
  out$slices <- rbind(old$slices, new$slices)
  out$clusters <- rbind(old$clusters, new$clusters)
  out$heldout <- if (is.null(old$heldout) && is.null(new$heldout)) {
    NULL
  } else {
    rbind(old$heldout, new$heldout)
  }
  out$splits <- if (is.null(old$splits)) {
    new$splits
  } else {
    rbind(old$splits, new$splits)
  }
  if (!is.null(old$split_merge)) {
    out$split_merge$tried <- old$split_merge$tried + new$split_merge$tried
    out$split_merge$taken <- old$split_merge$taken + new$split_merge$taken
    out$split_merge$guarded <- old$split_merge$guarded + new$split_merge$guarded
  }
  out$restarts <- old$restarts
  # The settings are the earlier fit's (lineage_update() passes them on), with
  # the labels, vocabulary and added flux dates as they now stand.
  out$params$seed <- old$params$seed
  if (!is.null(old$params$restarts)) {
    out$params$restarts <- old$params$restarts
  }
  out$params$updates <- c(old$params$updates, max(new$slices$slice))
  out$params$obs_weights <- isTRUE(old$params$obs_weights) ||
    isTRUE(new$params$obs_weights)
  out
}

# Line up a per-observation argument with the observation ids. Either named by
# id (any order, extra entries ignored) or unnamed and already in id order.
per_obs <- function(x, ids, what) {
  if (!is.null(names(x))) {
    if (!all(ids %in% names(x))) {
      stop("`", what, "` has no entry for some observations", call. = FALSE)
    }
    x <- x[ids]
  } else if (length(x) != length(ids)) {
    stop(
      "`",
      what,
      "` must have one entry per observation (",
      length(ids),
      "), ",
      "or be named by observation id",
      call. = FALSE
    )
  }
  unname(x)
}

# Observation weights scaled to average 1 over the fitted observations of each
# slice (`fitted`: TRUE for those not held out). A slice with no fitted
# observation is scaled over all of its own. Weights all equal within a slice
# come out exactly 1.
rescale_obs_weights <- function(w, slice, fitted) {
  for (s in unique(slice)) {
    in_s <- slice == s
    base <- if (any(in_s & fitted)) w[in_s & fitted] else w[in_s]
    # Dividing by the first of equal weights, not their mean, makes them exactly
    # 1 (a mean can round).
    w[in_s] <- w[in_s] / if (all(base == base[1])) base[1] else mean(base)
  }
  w
}

# ---- Argument checks of fit_temporal() ---------------------------------------

check_fit_data <- function(data) {
  stop_unless(is.data.frame(data), "`data` must be a data frame")
  missing_cols <- setdiff(c("obs", "item", "count"), names(data))
  stop_unless(
    length(missing_cols) == 0,
    "`data` needs the columns ",
    paste(missing_cols, collapse = ", ")
  )
}

# `carry_items = "asked"` works only with the plain carried mix. With the
# decayed counts carried (rho > 0), the rescaled mix can be off (carry = 0):
# the plain RCRP.
check_carry_settings <- function(
  carry_items,
  rho,
  carry,
  flux_carry,
  flux_detect
) {
  stop_unless(
    !(carry_items == "asked" && rho > 0),
    "`carry_items = \"asked\"` needs `rho = 0`"
  )
  stop_unless(
    !(carry_items == "asked" && flux_detect > 0),
    "`carry_items = \"asked\"` cannot be combined with `flux_detect` yet"
  )
  stop_unless(is_number(rho) && rho >= 0, "`rho` must be one number, 0 or more")
  if (rho > 0) {
    for (arg in c("carry", "flux_carry")) {
      value <- list(carry = carry, flux_carry = flux_carry)[[arg]]
      stop_unless(
        is_number(value) && value >= 0,
        "`",
        arg,
        "` must be one number, 0 or more"
      )
    }
  }
}

check_flux_settings <- function(
  flux_detect,
  flux_temper,
  flux_pool,
  flux_pool_mass,
  flux_prior,
  flux_dates
) {
  stop_unless(
    is_number(flux_detect) && flux_detect >= 0 && flux_detect < 1,
    "`flux_detect` must be one number from 0 (off) to below 1"
  )
  stop_unless(
    is_number(flux_temper) && flux_temper > 0,
    "`flux_temper` must be one positive number"
  )
  if (!is.null(flux_pool)) {
    check_flux_pool(flux_pool, flux_detect)
  }
  if (!is.null(flux_pool_mass)) {
    stop_unless(!is.null(flux_pool), "`flux_pool_mass` needs `flux_pool`")
    stop_unless(
      is_number(flux_pool_mass) && flux_pool_mass > 0,
      "`flux_pool_mass` must be one positive number"
    )
  }
  if (!is.null(flux_prior)) {
    check_flux_prior(flux_prior, flux_detect)
  }
  stop_unless(
    !(flux_detect > 0 && length(flux_dates) > 0),
    "Give `flux_dates` or `flux_detect`, not both"
  )
}

check_flux_pool <- function(flux_pool, flux_detect) {
  stop_unless(flux_detect > 0, "`flux_pool` needs `flux_detect` above 0")
  stop_unless(
    is.data.frame(flux_pool) &&
      all(c("item", "start", "end") %in% names(flux_pool)),
    "`flux_pool` must be a data frame with columns item, start and end"
  )
  dates <- tryCatch(
    as.Date(c(as.character(flux_pool$start), as.character(flux_pool$end))),
    error = function(e) NA
  )
  stop_unless(
    !anyNA(dates),
    "`flux_pool` start and end must be dates or \"YYYY-MM-DD\" strings"
  )
}

check_flux_prior <- function(flux_prior, flux_detect) {
  stop_unless(flux_detect > 0, "`flux_prior` needs `flux_detect` above 0")
  stop_unless(
    is.numeric(flux_prior) &&
      !is.null(names(flux_prior)) &&
      all(is.finite(flux_prior)) &&
      all(flux_prior > 0 & flux_prior < 1),
    "`flux_prior` must be a named vector of probabilities in (0, 1), ",
    "named by slice start date"
  )
  dates <- tryCatch(as.Date(names(flux_prior)), error = function(e) NA)
  stop_unless(
    !anyNA(dates),
    "`flux_prior` names must be \"YYYY-MM-DD\" slice start dates"
  )
}

# Checks the merge test's settings (`counts`: whole numbers of 1 or more;
# `numbers`: any numbers, `merge_evidence` positive) and returns the name
# guard for the sampler: NaN for none, Inf for "never", else the share.
check_merge_settings <- function(counts, numbers, merge_names) {
  for (arg in names(counts)) {
    value <- counts[[arg]]
    stop_unless(
      is_whole(value) && value >= 1,
      "`",
      arg,
      "` must be one whole number of 1 or more"
    )
  }
  for (arg in names(numbers)) {
    stop_unless(is_number(numbers[[arg]]), "`", arg, "` must be one number")
  }
  stop_unless(numbers$merge_evidence > 0, "`merge_evidence` must be positive")
  if (is.null(merge_names)) {
    return(NaN)
  }
  if (identical(merge_names, "never")) {
    return(Inf)
  }
  stop_unless(
    is_number(merge_names) && merge_names >= 0 && merge_names <= 1,
    "`merge_names` must be \"never\", a share from 0 to 1, or NULL"
  )
  merge_names
}

# `counts`: whole numbers of 0 or more; `split_near`: a share.
check_split_settings <- function(counts, split_near) {
  for (arg in names(counts)) {
    value <- counts[[arg]]
    stop_unless(
      is_whole(value) && value >= 0,
      "`",
      arg,
      "` must be one whole number of 0 or more"
    )
  }
  stop_unless(
    is_number(split_near) && split_near >= 0 && split_near <= 1,
    "`split_near` must be a share from 0 to 1"
  )
}

# ---- Per-observation inputs of fit_temporal() -------------------------------

obs_dates <- function(date, ids) {
  dates <- per_obs(date, ids, "date")
  dates <- tryCatch(
    as.Date(dates),
    error = function(e) {
      stop("`date` must be dates or \"YYYY-MM-DD\" strings", call. = FALSE)
    }
  )
  if (anyNA(dates)) {
    first_missing <- ids[which(is.na(dates))[1]]
    stop(
      "every observation needs a date (observation ",
      first_missing,
      " has none)",
      call. = FALSE
    )
  }
  dates
}

# Each observation's bag of names: distinct, trimmed, none empty.
obs_label_bags <- function(label, ids) {
  lapply(per_obs(label, ids, "label"), function(b) {
    b <- trimws(as.character(unlist(b)))
    unique(b[!is.na(b) & b != ""])
  })
}

# Each observation's one label, trimmed; "" for none.
obs_labels <- function(label, ids) {
  labs <- if (is.null(label)) {
    rep("", length(ids))
  } else {
    as.character(per_obs(label, ids, "label"))
  }
  labs[is.na(labs)] <- ""
  trimws(labs)
}

obs_holdout <- function(holdout, ids) {
  held <- if (is.null(holdout)) {
    logical(0)
  } else {
    as.logical(per_obs(holdout, ids, "holdout"))
  }
  stop_unless(
    !anyNA(held),
    "`holdout` must be TRUE or FALSE for every observation"
  )
  held
}

flux_dates_as_days <- function(flux_dates) {
  flux_day <- numeric(0)
  if (!is.null(flux_dates)) {
    flux_day <- as.numeric(tryCatch(as.Date(flux_dates), error = function(e) {
      NA
    }))
  }
  stop_unless(
    !anyNA(flux_day),
    "`flux_dates` must be dates or \"YYYY-MM-DD\" strings"
  )
  flux_day
}

# The first day of slice 0. A new fit starts on the earliest date, or on the
# last day lined up with `origin` that is on or before it. A continued fit
# (`res`, its state) keeps its slices, and every new observation must fall in
# a slice it has not fitted.
first_slice_day <- function(dates, ids, res, origin, slice_days) {
  t0 <- min(as.numeric(dates))
  if (!is.null(res)) {
    t0 <- res$t0
    first_new <- t0 + res$sampler$start * slice_days
    early <- which(as.numeric(dates) < first_new)
    if (length(early)) {
      stop(
        "lineage_update() can only add observations dated ",
        format(as.Date(first_new, origin = "1970-01-01")),
        " or later, after the last slice the fit covers (observation ",
        ids[early[1]],
        " is dated ",
        format(dates[early[1]]),
        "). To add observations to slices already fitted, refit with all the ",
        "data.",
        call. = FALSE
      )
    }
  } else if (!is.null(origin)) {
    day <- origin_day(origin)
    t0 <- day + floor((t0 - day) / slice_days) * slice_days
  }
  t0
}

# `origin` as a day number (days since 1970-01-01).
origin_day <- function(origin) {
  day <- if (length(origin) == 1) {
    as.numeric(tryCatch(as.Date(origin), error = function(e) NA))
  } else {
    NA
  }
  stop_unless(
    !is.na(day),
    "`origin` must be one date or \"YYYY-MM-DD\" string"
  )
  day
}

# The flux switch's prior log odds in every slice: `flux_detect`, or the
# probability `flux_prior` gives the slice (named by its start date).
flux_prior_logodds <- function(flux_prior, flux_detect, dates, t0, slice_days) {
  if (is.null(flux_prior)) {
    return(numeric(0))
  }
  n_sl <- floor((max(as.numeric(dates)) - t0) / slice_days) + 1
  starts <- as.character(as.Date(
    t0 + (seq_len(n_sl) - 1) * slice_days,
    origin = "1970-01-01"
  ))
  keys <- as.character(as.Date(names(flux_prior)))
  bad <- setdiff(keys, starts)
  stop_unless(
    length(bad) == 0,
    "`flux_prior` names a date that starts no slice: ",
    bad[1]
  )
  p_sl <- rep(flux_detect, n_sl)
  p_sl[match(keys, starts)] <- as.numeric(flux_prior)
  stats::qlogis(p_sl)
}

# ---- Labels of fit_temporal() ------------------------------------------------

# Rare labels carry little information and add a category each, so they are
# dropped. With smoothing = "all" (the paper's JavaScript) a label is used if
# it is seen min_label times in all the data, and the sampler numbers labels
# 0, 1, ... from the most common; ties go alphabetically (radix sort, so the
# order does not depend on the locale). With "forward", a label is used from
# the slice in which its running count reaches min_label (an observation in an
# earlier slice has it as no name), and labels are numbered by that slice,
# then by their running count then, then alphabetically, so no slice depends
# on later data.
#
# `bags`: each observation's bag of names, or NULL when each has one label in
# `labs` ("" for none). Returns the labels used, in the sampler's order
# (`used`), the label counts (`counts`), with forward smoothing each label's
# first slice and running count then (`from`, `at`), each observation's
# first label as a 0-based index (`y`, -1 for none), and with bags every name
# kept (`ptr`, `idx`).
label_codes <- function(bags, labs, obs_slice, forward, res, min_label) {
  multi <- !is.null(bags)
  # Each observation's names: a bag, or its one label (none if "").
  names_of <- bags
  nm_all <- if (multi) unlist(names_of) else unname(labs[labs != ""])
  n_names <- if (multi) lengths(names_of) else as.integer(labs != "")
  label_counts <- table(nm_all)
  label_counts <- stats::setNames(as.integer(label_counts), names(label_counts))
  lab_from <- integer(0)
  lab_at <- integer(0)
  if (forward) {
    prev <- if (is.null(res)) integer(0) else res$label_counts
    keys <- union(names(prev), names(label_counts))
    total <- stats::setNames(integer(length(keys)), keys)
    total[names(prev)] <- prev
    total[names(label_counts)] <- total[names(label_counts)] + label_counts
    from <- stats::setNames(rep(NA_integer_, length(keys)), keys)
    at <- from
    if (!is.null(res) && length(res$lab_from)) {
      from[names(res$lab_from)] <- res$lab_from
      at[names(res$lab_at)] <- res$lab_at
    }
    by_label <- split(rep(obs_slice, n_names), factor(nm_all, levels = keys))
    for (k in keys[is.na(from)]) {
      sl <- sort(by_label[[k]])
      c0 <- if (k %in% names(prev)) prev[[k]] else 0L
      hit <- which(c0 + seq_along(sl) >= min_label)[1]
      if (!is.na(hit)) {
        from[[k]] <- as.integer(sl[hit])
        at[[k]] <- as.integer(c0 + sum(sl <= sl[hit]))
      }
    }
    used <- as.character(names(from)[!is.na(from)])
    labels_used <- used[order(from[used], -at[used], used, method = "radix")]
    lab_from <- stats::setNames(as.integer(from[labels_used]), labels_used)
    lab_at <- stats::setNames(as.integer(at[labels_used]), labels_used)
    label_counts <- total
    # An observation's names are those already in use in its slice.
    keep_name <- function(b, s) b[!is.na(lab_from[b]) & lab_from[b] <= s]
    if (multi) names_of <- Map(keep_name, names_of, obs_slice)
  } else {
    labels_used <- as.character(names(label_counts)[label_counts >= min_label])
    if (length(labels_used) > 0) {
      by_count <- order(
        -as.integer(label_counts[labels_used]),
        labels_used,
        method = "radix"
      )
      labels_used <- labels_used[by_count]
    }
  }
  lab_ptr <- integer(0)
  lab_idx <- integer(0)
  if (multi) {
    # Names below min_label are dropped from each bag; y is the first name left
    # (it guides the start).
    idx <- lapply(names_of, function(b) {
      k <- match(b, labels_used) - 1L
      k[!is.na(k)]
    })
    lab_ptr <- c(0L, cumsum(lengths(idx)))
    lab_idx <- as.integer(unlist(idx))
    y <- vapply(idx, function(k) if (length(k)) k[1] else -1L, 0L)
  } else {
    # One name or none per observation (labs, "" for none); in a forward fit,
    # only a name already in use in the observation's slice (what keep_name()
    # keeps for bags).
    first <- labs
    first[first == ""] <- NA
    if (forward) {
      lf <- lab_from[match(first, names(lab_from))]
      first[!(!is.na(lf) & lf <= obs_slice)] <- NA
    }
    y <- match(first, labels_used) - 1L
    y[is.na(y)] <- -1L # -1: no label
  }

  list(
    used = labels_used,
    counts = label_counts,
    from = lab_from,
    at = lab_at,
    y = y,
    ptr = lab_ptr,
    idx = lab_idx
  )
}

# ---- Per-row inputs of fit_temporal() ----------------------------------------

check_rows <- function(part, item, count) {
  stop_unless(!anyNA(part), "`part` must not be missing")
  stop_unless(
    !(anyNA(item) || anyNA(count) || any(count < 0)),
    "`item` and `count` must not be missing or negative"
  )
  stop_unless(!any(is.infinite(count)), "`count` must be finite")
}

# Signature items for the split guard: distinct (observation, item) pairs with
# a positive count, in the guard's parts and not dropped, as 0-based
# observation rows (`obs`) and item ids (`item`). The guard's parts are
# `guard_parts`, or the parts not given a weight below 1; the items dropped are
# `guard_drop`, or the items given a weight below 1.
guard_signatures <- function(
  part,
  item,
  count,
  row_i,
  part_weights,
  item_weights,
  guard_parts,
  guard_drop
) {
  if (is.null(guard_parts)) {
    low_parts <- names(part_weights)[part_weights < 1]
    keep_part <- !(part %in% low_parts)
  } else {
    keep_part <- part %in% as.character(guard_parts)
  }
  if (is.null(guard_drop)) {
    guard_drop <- names(item_weights)[item_weights < 1]
  }
  keep <- keep_part & count > 0 & !(item %in% as.character(guard_drop))
  pairs <- unique(data.frame(
    o = row_i[keep] - 1L,
    i = item[keep],
    stringsAsFactors = FALSE
  ))
  list(obs = pairs$o, item = match(pairs$i, unique(pairs$i)) - 1L)
}

# Card pool for the flux switch: per slice, the token ids (as the sampler
# numbers them: a continued fit's vocabulary first, then the tokens of rows
# with positive weight, `tokens`, by first appearance) whose item is in the
# pool on some day of the slice. Items not in `flux_pool` are always in.
# Returns the pool packed (`ptr`, `idx`) and its total prior mass: `pool_mass`;
# else beta x the median pool size with smoothing "all"; else -1, for the
# sampler to set beta per token of each slice's pool (seen so far), as a median
# over all slices would depend on later data.
flux_card_pool <- function(
  flux_pool,
  pool_mass,
  tokens,
  res,
  dates,
  t0,
  slice_days,
  forward,
  beta
) {
  tok_ids <- unique(c(if (!is.null(res)) res$sampler$vocab, tokens))
  tok_item <- sub("^[^\r]*\r", "", tok_ids)
  n_sl <- floor((max(as.numeric(dates)) - t0) / slice_days) + 1
  s_from <- t0 + (seq_len(n_sl) - 1) * slice_days
  s_to <- s_from + slice_days
  fp_item <- as.character(flux_pool$item)
  fp_a <- as.numeric(as.Date(flux_pool$start))
  fp_b <- as.numeric(as.Date(flux_pool$end))
  ruled <- tok_item %in% fp_item
  idx <- vector("list", n_sl)
  for (s in seq_len(n_sl)) {
    ok_items <- unique(fp_item[fp_a < s_to[s] & fp_b > s_from[s]])
    idx[[s]] <- which(!ruled | tok_item %in% ok_items) - 1L
  }
  sizes <- lengths(idx)
  mass <- if (!is.null(pool_mass)) {
    pool_mass
  } else if (forward) {
    -1
  } else {
    beta * stats::median(sizes)
  }
  list(
    ptr = c(0L, cumsum(sizes)),
    idx = as.integer(unlist(idx)),
    mass = as.numeric(mass)
  )
}

# ---- Output of fit_temporal() ------------------------------------------------

# The sampler's merges with lineages numbered as in the fit (`first_seen`):
# the merge table (a continued fit's merges follow the earlier fit's, and the
# merges pending at its end), each observation's lineage after following
# every merge to the lineage it joined (chains included), and the merges
# pending at the end of this fit (for lineage_update()). Every lineage merged
# had observations, so its id is in first_seen.
follow_merges <- function(out, first_seen, z_raw, res, previous) {
  as_table <- function(m) {
    data.frame(
      slice = m$slice + 1L,
      merged = match(m$merged, first_seen),
      into = match(m$into, first_seen),
      cos = m$cos,
      log_bf = m$log_bf
    )
  }
  table <- as_table(out$merges)
  if (!is.null(res)) {
    table <- rbind(previous$merges, res$pending_merges, table)
  }
  alias <- seq_along(first_seen)
  for (m in seq_len(nrow(table))) {
    alias[alias == table$merged[m]] <- table$into[m]
  }
  pending <- NULL
  if (!is.null(out$state)) {
    pending <- as_table(out$state$pending_merges)
  }
  list(table = table, z = alias[z_raw], pending = pending)
}

# The split guard's settings as c(sig, hi, lo), or NULL for no guard.
check_split_guard <- function(guard) {
  if (is.null(guard) || isFALSE(guard)) {
    return(NULL)
  }
  out <- c(sig = 5, hi = 0.75, lo = 0.15)
  if (isTRUE(guard)) {
    return(out)
  }
  if (
    !(is.numeric(guard) &&
      !is.null(names(guard)) &&
      all(names(guard) %in% names(out)) &&
      !anyDuplicated(names(guard)) &&
      all(is.finite(guard)))
  ) {
    stop(
      "`split_guard` must be TRUE, NULL, or a named vector with any of sig, ",
      "hi and lo",
      call. = FALSE
    )
  }
  out[names(guard)] <- guard
  if (out[["sig"]] < 1 || out[["sig"]] != floor(out[["sig"]])) {
    stop("`split_guard` sig must be a whole number of 1 or more", call. = FALSE)
  }
  if (
    out[["hi"]] < 0 || out[["hi"]] > 1 || out[["lo"]] < 0 || out[["lo"]] > 1
  ) {
    stop("`split_guard` hi and lo must be shares from 0 to 1", call. = FALSE)
  }
  out
}

# The label-accuracy prior's settings for the sampler: `p`, one accuracy per
# label used (empty when off), `strength`, `half_life` (0: no drift) and `day`
# (the day the accuracy holds on, as a number). With `forward`, the prior is
# kept even with fewer than two labels (later slices of the fit, or of an
# update, can have more; the sampler uses it only in slices with two or more),
# and a default strength is a placeholder (the sampler sets it slice by slice).
accuracy_prior <- function(
  accuracy,
  labels_used,
  strength,
  label_beta,
  half_life,
  date,
  t0,
  forward = FALSE
) {
  off <- list(p = numeric(0), strength = 0, half_life = 0, day = NA_real_)
  if (is.null(accuracy)) {
    if (!is.null(strength)) {
      stop("`label_strength` needs `label_accuracy`", call. = FALSE)
    }
    return(off)
  }
  L <- length(labels_used)
  if (inherits(accuracy, "label_accuracy")) {
    if (is.null(strength)) {
      strength <- accuracy$strength
    }
    accuracy <- accuracy$prior
  }
  if (
    !(is.numeric(accuracy) &&
      length(accuracy) >= 1 &&
      all(is.finite(accuracy)) &&
      all(accuracy > 0 & accuracy < 1))
  ) {
    stop("`label_accuracy` must hold shares above 0 and below 1", call. = FALSE)
  }
  nm <- names(accuracy)
  if (is.null(nm)) {
    nm <- rep("", length(accuracy))
  }
  nm[is.na(nm)] <- ""
  if (sum(nm == "") != 1) {
    stop(
      "`label_accuracy` needs exactly one unnamed entry: the accuracy of ",
      "names not listed",
      call. = FALSE
    )
  }
  if (anyDuplicated(nm[nm != ""])) {
    stop("`label_accuracy` names a label twice", call. = FALSE)
  }
  if (is.null(strength)) {
    strength <- if (forward) label_beta else L * label_beta
  }
  if (
    !(is.numeric(strength) &&
      length(strength) == 1 &&
      is.finite(strength) &&
      strength > 0)
  ) {
    stop("`label_strength` must be one positive number", call. = FALSE)
  }
  if (
    !(is.numeric(half_life) &&
      length(half_life) == 1 &&
      !is.na(half_life) &&
      half_life > 0)
  ) {
    stop(
      "`label_accuracy_half_life` must be a positive number of days, or Inf",
      call. = FALSE
    )
  }
  day <- t0
  if (!is.null(date)) {
    day <- if (length(date) == 1) {
      as.numeric(tryCatch(as.Date(date), error = function(e) NA))
    } else {
      NA
    }
    if (is.na(day)) {
      stop(
        "`label_accuracy_date` must be one date or \"YYYY-MM-DD\" string",
        call. = FALSE
      )
    }
  }
  if (L < 2 && !forward) {
    return(off)
  } # one name or none: names carry no information either way
  p <- rep(accuracy[[which(nm == "")]], L)
  hit <- match(labels_used, nm)
  p[!is.na(hit)] <- accuracy[hit[!is.na(hit)]]
  list(
    p = unname(as.numeric(p)),
    strength = strength,
    half_life = if (is.finite(half_life)) half_life else 0,
    day = as.numeric(day)
  )
}

# The revival settings, as lineage_fit() and lineage_baseline() take them.
check_revival_settings <- function(
  revive,
  revive_days,
  revive_max_days = 8 * revive_days,
  revive_min_obs = 5,
  revive_label_weight = 0.5
) {
  stop_unless(
    is.numeric(revive) &&
      length(revive) == 1 &&
      is.finite(revive) &&
      revive >= 0,
    "`revive` must be one number, 0 or more (0: off)"
  )
  stop_unless(
    is.numeric(revive_days) &&
      length(revive_days) == 1 &&
      is.finite(revive_days) &&
      revive_days > 0,
    "`revive_days` must be one positive number"
  )
  stop_unless(
    is.numeric(revive_max_days) &&
      length(revive_max_days) == 1 &&
      !is.na(revive_max_days) &&
      revive_max_days > 0,
    "`revive_max_days` must be one positive number (Inf: never expire)"
  )
  stop_unless(
    is_whole(revive_min_obs) && revive_min_obs >= 1,
    "`revive_min_obs` must be one whole number of 1 or more"
  )
  stop_unless(
    is.numeric(revive_label_weight) &&
      length(revive_label_weight) == 1 &&
      is.finite(revive_label_weight) &&
      revive_label_weight >= 0 &&
      revive_label_weight <= 1,
    "`revive_label_weight` must be one number from 0 to 1"
  )
}
