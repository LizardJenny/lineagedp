#' Fit the temporal Dirichlet process mixture
#'
#' Groups dated observations into clusters, one time slice at a time, and carries each cluster forward
#' from slice to slice so that it keeps its identity. A cluster followed through time is a *lineage*:
#' it can drift, split off from another lineage, appear, or die out.
#'
#' @section Data:
#' An observation is a set of counted items with a date. In a card game it is a decklist and its cards;
#' in legislation, a bill and the provisions or acts it cites; in malware analysis, a sample and its
#' features; for software, a project and its dependencies.
#'
#' `data` is in long form, one row per item of each observation. Items can optionally be split into
#' *parts*, such as a deck's main deck and sideboard, or a project's runtime and development
#' dependencies. The same item in two parts is treated as two different items, and each part can get
#' its own weight through `part_weights`.
#'
#' @section The model:
#' Time is cut into slices of `slice_days` days, starting on the first date in the data, or lined up
#' with `origin` if given. Within a slice the observations are clustered by a
#' Dirichlet process mixture of Dirichlet-multinomials, fitted by Gibbs sampling. What links the slices
#' is the prior: each cluster's item counts from earlier slices are decayed (half-life `half_life`
#' days), rescaled to a fixed total of `carry` weighted copies, and used as that cluster's prior in the
#' next slice. Its number of observations, decayed the same way, is its prior weight in the Chinese
#' restaurant process. A cluster whose decayed weight falls below `min_mass` is closed for good.
#'
#' Rescaling the carried counts to a fixed total, rather than letting them decay, is the main design
#' choice. It makes a lineage's item mix equally firm whether it has 5 or 500 observations behind it,
#' so a big lineage cannot absorb everything near it and a small one is not forgotten after a quiet
#' week.
#'
#' @section Weights:
#' All domain knowledge enters through weights; with none, every copy of every item counts 1.
#' `item_weights` lowers (or raises) the weight of named items. Use it for items found in most
#' observations whatever their lineage, which otherwise dominate the counts without telling lineages
#' apart: lands in a card game, or a near-universal dependency. `part_weights` does the same for
#' parts. The paper's setup for a card game is
#' `item_weights = setNames(rep(0.3, length(lands)), lands)` and `part_weights = c(side = 0.55)`.
#'
#' @section Labels:
#' Observations often come with an external label that is right most of the time: a community deck
#' name, an antivirus family name. With `label`, the label is modelled as a second, noisy observation of
#' the cluster (a categorical with Dirichlet smoothing `label_beta`, its log likelihood multiplied by
#' `label_weight`). Labels also set where the sampler starts in each slice: observations that share a
#' label are first placed together, in the carried cluster that fits them best or in a new one. The
#' Gibbs sweeps can then move any of them.
#'
#' @section Flux:
#' Some dates bring sudden change: a ban or a set release in a card game, a new parliament, a major
#' framework release. Lineages then change many items at once and a strong carried prior would cut them
#' in two. For `flux_days` after each of `flux_dates`, the carry is `flux_carry` instead of `carry`.
#'
#' @param data A data frame with one row per item of each observation: columns `obs` (the
#'   observation's id), `item` and `count`, and optionally `part` (any labels; all one part if absent).
#' @param date The date of each observation: a `Date` or `"YYYY-MM-DD"` vector, either named by
#'   observation id or in the order the ids first appear in `data`.
#' @param label Optional external label of each observation, laid out like `date`. `NA`, `""` and
#'   labels with fewer than `min_label` observations count as no label. `NULL` fits the items alone.
#' @param item_weights Optional named vector: copies of each named item count this much. Items not
#'   named count 1. A weight of 0 drops the item.
#' @param part_weights Optional named vector: copies in each named part count this much. Parts not
#'   named count 1.
#' @param carry Strength of the carried item mix as a prior, in weighted copies.
#' @param flux_dates Optional dates of sudden change; see the Flux section.
#' @param flux_carry The carry in the `flux_days` days after a flux date.
#' @param flux_days Length of the weaker carry after each flux date.
#' @param half_life Half-life, in days, of a cluster's carried mass.
#' @param slice_days Length of a slice in days.
#' @param origin Optional date that starts a slice: a `Date` or `"YYYY-MM-DD"`. Slices are lined up so
#'   that one starts on `origin`, every `slice_days` days before and after it; the date can fall before,
#'   inside or after the data. The first slice is the one holding the earliest observation, so it can
#'   start before that observation and hold only a few days of data; no observation is dropped. For
#'   weeks running Monday to Sunday, pass any Monday. `NULL` (the default) starts the first slice on
#'   the earliest date.
#' @param alpha Concentration: the prior weight of a new cluster in each slice.
#' @param beta Dirichlet smoothing of a cluster's item mix.
#' @param label_weight Weight of the label as evidence (0 turns the label likelihood off, but labels
#'   still guide the starting placement).
#' @param label_beta Dirichlet smoothing of a cluster's label mix.
#' @param min_label A label needs at least this many observations to be used.
#' @param min_mass A cluster whose carried mass falls below this is closed.
#' @param sweeps Gibbs sweeps per slice.
#' @param seed Seed for the sampler. The same data and seed always give the same fit.
#' @param holdout Optional logical vector, laid out like `date`: observations to leave out of the fit
#'   and score by their log predictive probability (`heldout` in the value). Comparing these scores
#'   across settings is the way to tune `carry` and the rest without ground truth.
#'
#' @return An object of class `lineage_fit`, a list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `date`, `label`, `slice` and `lineage` (an integer
#'     id, numbered in order of first appearance; `NA` for held-out observations).}
#'   \item{`slices`}{One row per slice: `slice`, `from` (its first day), `n` (observations fitted) and
#'     `flux` (whether the weaker carry applied).}
#'   \item{`clusters`}{One row per lineage and slice it has observations in: `slice`, `lineage`, `n`
#'     and `carried` (its decayed mass coming into the slice).}
#'   \item{`heldout`}{With `holdout`, one row per held-out observation: `obs`, and its log predictive
#'     probability `ahead` (before its slice is fitted, as a forecast) and `within` (after).}
#'   \item{`params`}{The settings, the labels used, the vocabulary size and the per-slice decay.}
#' }
#'
#' @seealso [lineages()] and [lineage_shares()] to summarise a fit, [plot.lineage_fit()] to draw it,
#'   [lineage_seeds()] to check it against other seeds, [lineage_variants()] to split lineages into variants,
#'   [simulate_lineages()] for test data.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' fit <- lineage_fit(sim$data, date = sim$info$date, label = sim$info$label)
#' fit
#'
#' # The simulated data comes with weights in the card-game style (low-weight items, a secondary part):
#' fit <- lineage_fit(
#'   sim$data, sim$info$date, sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' lineages(fit)
#' @export
lineage_fit <- function(data,
                        date,
                        label = NULL,
                        item_weights = NULL,
                        part_weights = NULL,
                        carry = 500,
                        flux_dates = NULL,
                        flux_carry = 300,
                        flux_days = 21,
                        half_life = 7,
                        slice_days = 7,
                        origin = NULL,
                        alpha = 3,
                        beta = 0.03,
                        label_weight = 1,
                        label_beta = 0.5,
                        min_label = 5,
                        min_mass = 0.05,
                        sweeps = 30,
                        seed = 1,
                        holdout = NULL) {
  # ---- Check the arguments -------------------------------------------------------------------------
  stopifnot(is.data.frame(data))
  missing_cols <- setdiff(c("obs", "item", "count"), names(data))
  if (length(missing_cols) > 0) {
    stop("`data` needs the columns ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  positive <- c("carry", "flux_carry", "flux_days", "half_life", "slice_days", "alpha", "beta",
                "label_beta", "min_mass")
  for (arg in positive) {
    value <- get(arg)
    if (!(is.numeric(value) && length(value) == 1 && is.finite(value) && value > 0)) {
      stop("`", arg, "` must be one positive number", call. = FALSE)
    }
  }
  if (!(is.numeric(sweeps) && length(sweeps) == 1 && sweeps >= 0)) {
    stop("`sweeps` must be a count", call. = FALSE)
  }
  # The sampler's generator takes a 32-bit unsigned seed.
  if (!(is.numeric(seed) && length(seed) == 1 && is.finite(seed) &&
        seed >= 0 && seed < 2^32 && seed == floor(seed))) {
    stop("`seed` must be a whole number from 0 to 2^32 - 1", call. = FALSE)
  }
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  ids <- unique(as.character(data$obs))
  n <- length(ids)
  if (n == 0) stop("`data` has no rows", call. = FALSE)

  # ---- One value per observation -------------------------------------------------------------------
  dates <- per_obs(date, ids, "date")
  dates <- tryCatch(
    as.Date(dates),
    error = function(e) stop("`date` must be dates or \"YYYY-MM-DD\" strings", call. = FALSE)
  )
  if (anyNA(dates)) {
    first_missing <- ids[which(is.na(dates))[1]]
    stop("every observation needs a date (observation ", first_missing, " has none)", call. = FALSE)
  }

  labs <- if (is.null(label)) rep("", n) else as.character(per_obs(label, ids, "label"))
  labs[is.na(labs)] <- ""
  labs <- trimws(labs)

  # Rare labels carry little information and add a category each, so they are dropped. The sampler
  # numbers labels 0, 1, ... from the most common; ties go alphabetically (radix sort, so the order
  # does not depend on the locale).
  label_counts <- table(labs[labs != ""])
  labels_used <- as.character(names(label_counts)[label_counts >= min_label])
  if (length(labels_used) > 0) {
    by_count <- order(-as.integer(label_counts[labels_used]), labels_used, method = "radix")
    labels_used <- labels_used[by_count]
  }
  y <- match(labs, labels_used) - 1L
  y[is.na(y)] <- -1L  # -1: no label

  held <- if (is.null(holdout)) logical(0) else as.logical(per_obs(holdout, ids, "holdout"))
  if (anyNA(held)) stop("`holdout` must be TRUE or FALSE for every observation", call. = FALSE)

  flux_day <- numeric(0)
  if (!is.null(flux_dates)) {
    flux_day <- as.numeric(tryCatch(as.Date(flux_dates), error = function(e) NA))
  }
  if (anyNA(flux_day)) stop("`flux_dates` must be dates or \"YYYY-MM-DD\" strings", call. = FALSE)

  # Slice 0 starts on the last day lined up with `origin` that is on or before the earliest date.
  t0 <- min(as.numeric(dates))
  if (!is.null(origin)) {
    origin_day <- if (length(origin) == 1) as.numeric(tryCatch(as.Date(origin), error = function(e) NA)) else NA
    if (is.na(origin_day)) stop("`origin` must be one date or \"YYYY-MM-DD\" string", call. = FALSE)
    origin <- as.Date(origin_day, origin = "1970-01-01")
    t0 <- origin_day + floor((t0 - origin_day) / slice_days) * slice_days
  }

  # ---- One value per row ---------------------------------------------------------------------------
  part <- row_parts(data)
  item <- as.character(data$item)
  count <- as.numeric(data$count)
  if (anyNA(part)) stop("`part` must not be missing", call. = FALSE)
  if (anyNA(item) || anyNA(count) || any(count < 0)) {
    stop("`item` and `count` must not be missing or negative", call. = FALSE)
  }
  x <- row_weights(data, item_weights, part_weights)

  # The sampler only needs to know which rows are the same token, so part and item are pasted with a
  # separator that will not occur in either.
  token <- paste(part, item, sep = "\r")

  # ---- Fit -----------------------------------------------------------------------------------------
  out <- dp_temporal_cpp(
    row_obs = match(as.character(data$obs), ids) - 1L,
    row_key = token,
    row_x = x,
    n = n,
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
    flux_days = flux_days,
    min_mass = min_mass,
    sweeps = as.integer(sweeps),
    seed = seed,
    base_strength = 0,
    split_merge = 0L,
    sm_scans = 0L,
    sm_near = 0,
    stop_after = 0L,
    t0_in = t0
  )

  # ---- Tidy the output -----------------------------------------------------------------------------
  # The sampler's cluster ids are internal. Renumber lineages 1, 2, ... in the order they first
  # appear (by slice, then by the observations' order), so ids are stable and readable.
  z <- out$z
  z[z < 0] <- NA_integer_  # held out
  first_seen <- unique(z[order(out$slice)])
  first_seen <- first_seen[!is.na(first_seen)]
  z <- match(z, first_seen)
  cluster_id <- match(out$cl_id, first_seen)

  n_slices <- length(out$slice_n)
  first_day <- as.Date(out$t0, origin = "1970-01-01")

  obs_table <- data.frame(
    obs = ids,
    date = dates,
    label = if (is.null(label)) NA_character_ else labs,
    slice = out$slice + 1L,
    lineage = z,
    stringsAsFactors = FALSE
  )
  slice_table <- data.frame(
    slice = seq_len(n_slices),
    from = first_day + (seq_len(n_slices) - 1) * slice_days,
    n = out$slice_n,
    flux = out$flux
  )
  cluster_table <- data.frame(
    slice = out$cl_slice + 1L,
    lineage = cluster_id,
    n = out$cl_n,
    carried = out$cl_carried
  )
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
    flux_dates = if (is.null(flux_dates)) NULL else as.Date(flux_dates),
    flux_carry = flux_carry,
    flux_days = flux_days,
    half_life = half_life,
    slice_days = slice_days,
    origin = origin,
    alpha = alpha,
    beta = beta,
    label_weight = label_weight,
    label_beta = label_beta,
    min_label = min_label,
    item_weights = item_weights,
    part_weights = part_weights,
    min_mass = min_mass,
    sweeps = sweeps,
    seed = seed,
    labels_used = labels_used,
    vocabulary = out$V,
    delta = out$delta
  )

  structure(
    list(
      obs = obs_table,
      slices = slice_table,
      clusters = cluster_table,
      heldout = heldout_table,
      params = params
    ),
    class = "lineage_fit"
  )
}

# Line up a per-observation argument with the observation ids. Either named by id (any order, extra
# entries ignored) or unnamed and already in id order.
per_obs <- function(x, ids, what) {
  if (!is.null(names(x))) {
    if (!all(ids %in% names(x))) {
      stop("`", what, "` has no entry for some observations", call. = FALSE)
    }
    x <- x[ids]
  } else if (length(x) != length(ids)) {
    stop("`", what, "` must have one entry per observation (", length(ids), "), ",
         "or be named by observation id", call. = FALSE)
  }
  unname(x)
}
