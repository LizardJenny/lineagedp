#' Split lineages into variants
#'
#' A lineage often holds a few distinct *variants*: versions that share the lineage's core but differ in a
#' handful of items (two decks on the same shell with different finishers, a malware family with two
#' payloads). `lineage_variants()` finds them by running a second Dirichlet process mixture inside each
#' lineage. The lineages are fixed; observations only move between the variants of their own lineage.
#' Variants smaller than `min_size` are folded into the lineage's biggest variant.
#'
#' @section Methods:
#' `method = "temporal"` (the default) fits each lineage's observations with the same temporal model as
#' [lineage_fit()], one level down. Each variant carries its item mix forward slice by slice, so it can
#' follow its lineage as the lineage drifts, and a lineage that only drifts stays one variant. A new
#' variant's prior is centred on the lineage's own mix of the slice before (at strength `base`), so only
#' the items that set it apart count as evidence for it. Split-merge moves (Jain and Neal 2004) let a
#' variant that many observations switch to at once open in one step. No labels are used. Lineages with
#' fewer than `2 * min_size` observations are left whole.
#'
#' `method = "pooled"` is the earlier pass: all of a lineage's observations are pooled over time and
#' each variant's item mix has the prior Dirichlet(`carry` x the lineage's own item mix), so `carry` sets
#' how far a variant may stray from its lineage. Because it ignores time, it tends to cut a long-lived,
#' drifting lineage into eras. [promote_variants()] uses this pass when it is given a fit.
#'
#' Either way the counts are tempered: every weighted copy counts `evidence`, because copies in one
#' observation are not independent draws, and counting them in full splits lineages too readily.
#'
#' @section Per-lineage item weights:
#' With `flex > 0`, each lineage's items are weighted by how well they could tell its variants apart,
#' learned from the lineage itself (no labels). An item held by nearly every observation of the lineage
#' (its core) or by almost none says little about which variant an observation belongs to; an item held
#' by some observations and not others (a flex slot) says the most. For an item held by a share `p` of
#' the lineage's observations, the weight is `(1 - flex) + flex * H(p)`, where `H(p)` is the binary
#' entropy in bits (1 at `p = 0.5`, 0 at `p = 0` or 1). Items are counted per part, so a card in the
#' main deck and the same card in the sideboard are weighted apart. The weights then are scaled so the
#' lineage's total weighted count is unchanged, so `evidence` keeps its meaning: the core counts less and
#' the flex slots count more. The shares pool the lineage over time and count observations holding an
#' item, not copies. `flex = 0` (the default) leaves the weights as they are.
#'
#' @param fit A `lineage_fit`, or a data frame with columns `obs` and `lineage`.
#' @param data The data the fit was made from, as for [lineage_fit()].
#' @param item_weights,part_weights As for [lineage_fit()]; use the same weights as the fit.
#' @param method `"temporal"` or `"pooled"`; see the Methods section.
#' @param date The date of each observation, as for [lineage_fit()]. Only the temporal method uses it,
#'   and it can be left out when `fit` is a `lineage_fit` (which keeps the dates) or has a `date` column.
#' @param min_n Only lineages with at least this many observations are split.
#' @param alpha Concentration of the variants' Dirichlet process: how readily a new variant opens.
#' @param carry Temporal: strength of a variant's carried item mix as its prior in the next slice
#'   (default 500). Pooled: strength of the lineage's item mix as the prior of each variant (default 50).
#' @param evidence Every weighted copy counts this much (default 0.35 temporal, 0.25 pooled).
#' @param base Temporal only: strength of the lineage's previous-slice item mix as a new variant's prior.
#' @param split_merge Temporal only: split-merge proposals after each sweep (0 turns them off).
#' @param split_near Temporal only: share of split-merge proposals that pair an observation with one of
#'   its 10 nearest neighbours in the slice, rather than with any observation.
#' @param split_scans Temporal only: restricted Gibbs scans that set up each split-merge proposal.
#' @param stop_after Temporal only: a slice's sweeps stop once no observation has moved for this many
#'   sweeps in a row (0 runs all `sweeps`).
#' @param slice_days,half_life,beta,min_mass Temporal only: as for [lineage_fit()], within each lineage.
#' @param init Pooled only: number of variants the sampler starts from (fewer in small lineages).
#' @param sweeps Gibbs sweeps (per slice for the temporal method, per lineage for the pooled one).
#' @param min_size Variants with fewer observations are folded into the biggest.
#' @param flex From 0 to 1: how far each lineage's items are reweighted by how much they vary within it,
#'   so its core counts less and its flex slots more (see Per-lineage item weights). 0, the default,
#'   turns it off.
#' @param seed Seed for the sampler. The temporal method restarts it for each lineage; the pooled method
#'   uses one stream across lineages, biggest first.
#' @param cores Temporal only: lineages fitted at once, in forked processes (Unix only; elsewhere one at a
#'   time). Each lineage is fitted alone with the same seed, so the answer does not depend on `cores`.
#'
#' @return An object of class `lineage_variants`, a list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `lineage` and `variant` (1 for the lineage's biggest
#'     variant, 2 for the next, and so on; 1 for every observation of a lineage that isn't split; `NA`
#'     where the lineage is `NA`).}
#'   \item{`variants`}{One row per lineage and variant: `lineage`, `variant` and `n`.}
#'   \item{`params`}{The settings, including `method`.}
#' }
#'
#' @references
#' Jain, S. and Neal, R. M. (2004). A split-merge Markov chain Monte Carlo procedure for the Dirichlet
#' process mixture model. *Journal of Computational and Graphical Statistics*, 13(1), 158-182.
#'
#' @seealso [promote_variants()] to make distinct variants lineages of their own.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' v <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights)
#' v$variants
#'
#' # The earlier pass, which pools each lineage over time:
#' pooled <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights, method = "pooled")
#' @export
lineage_variants <- function(fit,
                             data,
                             item_weights = NULL,
                             part_weights = NULL,
                             method = c("temporal", "pooled"),
                             date = NULL,
                             min_n = 40,
                             alpha = 0.5,
                             carry = NULL,
                             evidence = NULL,
                             base = 50,
                             split_merge = 5,
                             split_near = 0.9,
                             split_scans = 2,
                             stop_after = 3,
                             slice_days = 7,
                             half_life = 7,
                             beta = 0.03,
                             min_mass = 0.05,
                             init = 4,
                             sweeps = 30,
                             min_size = 5,
                             flex = 0,
                             seed = 1,
                             cores = 1) {
  method <- match.arg(method)
  temporal <- method == "temporal"
  if (is.null(carry)) carry <- if (temporal) 500 else 50
  if (is.null(evidence)) evidence <- if (temporal) 0.35 else 0.25

  lin <- lineage_table(fit)
  stopifnot(is.data.frame(data), all(c("obs", "item", "count") %in% names(data)))
  positive <- c("alpha", "carry", "evidence", "slice_days", "half_life", "beta", "min_mass")
  for (arg in positive) {
    value <- get(arg)
    if (!(is.numeric(value) && length(value) == 1 && is.finite(value) && value > 0)) {
      stop("`", arg, "` must be one positive number", call. = FALSE)
    }
  }
  for (arg in c("base", "split_merge", "split_scans", "stop_after")) {
    value <- get(arg)
    if (!(is.numeric(value) && length(value) == 1 && is.finite(value) && value >= 0)) {
      stop("`", arg, "` must be one number, 0 or more", call. = FALSE)
    }
  }
  if (!(is.numeric(split_near) && length(split_near) == 1 && split_near >= 0 && split_near <= 1)) {
    stop("`split_near` must be a number from 0 to 1", call. = FALSE)
  }
  if (!(is.numeric(flex) && length(flex) == 1 && is.finite(flex) && flex >= 0 && flex <= 1)) {
    stop("`flex` must be a number from 0 to 1", call. = FALSE)
  }
  if (!(is.numeric(seed) && length(seed) == 1 && is.finite(seed) &&
        seed >= 0 && seed < 2^32 && seed == floor(seed))) {
    stop("`seed` must be a whole number from 0 to 2^32 - 1", call. = FALSE)
  }
  if (!(is.numeric(cores) && length(cores) == 1 && is.finite(cores) && cores >= 1 && cores == floor(cores))) {
    stop("`cores` must be a whole number, 1 or more", call. = FALSE)
  }
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  ids <- unique(as.character(data$obs))
  lineage <- lin$lineage[match(ids, lin$obs)]

  # Lineages to split: big enough, biggest first, ties by lineage id. The pooled sampler uses one random
  # stream across lineages, so for it this order is part of what a seed means.
  sizes <- table(lineage)
  big <- as.integer(names(sizes)[sizes >= min_n])
  big <- big[order(-as.integer(sizes[as.character(big)]), big)]
  groups <- lapply(big, function(k) which(lineage == k))

  # Tempering multiplies after the weights, the order the JavaScript multiplies in.
  x <- row_weights(data, item_weights, part_weights) * evidence
  token <- paste(row_parts(data), as.character(data$item), sep = "\r")
  row_obs <- match(as.character(data$obs), ids)
  if (flex > 0) x <- flex_weights(x, token, row_obs, as.numeric(data$count), groups, flex)

  if (temporal) {
    days <- variant_days(fit, date, ids)
    obs_rows <- rows_by_obs(row_obs, length(ids))
    # Each lineage is fitted alone with the same seed, so running them in parallel gives the same answer.
    # Biggest first (the order of `groups`), each handed out as a process frees up.
    each <- if (cores > 1 && .Platform$OS.type == "unix") {
      function(x, f) parallel::mclapply(x, f, mc.cores = cores, mc.preschedule = FALSE)
    } else {
      lapply
    }
    split <- each(groups, function(members) {
      temporal_variants(members, obs_rows, token, x, days, alpha = alpha, carry = carry, base = base,
                        split_merge = split_merge, split_near = split_near,
                        split_scans = split_scans, stop_after = stop_after, slice_days = slice_days, half_life = half_life,
                        beta = beta, min_mass = min_mass, sweeps = sweeps, min_size = min_size,
                        seed = seed)
    })
  } else {
    split <- split_variants_cpp(
      row_obs = row_obs - 1L,
      row_key = token,
      row_x = x,
      n = length(ids),
      groups = lapply(groups, function(members) members - 1L),
      alpha = alpha,
      tight = carry,
      init = as.integer(init),
      sweeps = as.integer(sweeps),
      min_size = as.integer(min_size),
      seed = seed
    )
    split <- lapply(split, function(variants) lapply(variants, function(members) members + 1L))
  }

  # Number variants within each lineage, biggest first. Lineages that weren't split are all variant 1.
  variant <- ifelse(is.na(lineage), NA_integer_, 1L)
  for (g in seq_along(split)) {
    members <- split[[g]]
    for (b in seq_along(members)) variant[members[[b]]] <- b
  }

  obs_table <- data.frame(obs = ids, lineage = lineage, variant = variant, stringsAsFactors = FALSE)
  fitted <- obs_table[!is.na(obs_table$lineage), ]
  counts <- stats::aggregate(list(n = fitted$obs), by = list(variant = fitted$variant, lineage = fitted$lineage),
                             FUN = length)
  counts <- counts[order(counts$lineage, counts$variant), c("lineage", "variant", "n")]
  rownames(counts) <- NULL

  params <- list(method = method, item_weights = item_weights, part_weights = part_weights,
                 min_n = min_n, alpha = alpha, carry = carry, evidence = evidence)
  params <- c(params, if (temporal) {
    list(base = base, split_merge = split_merge, split_near = split_near, split_scans = split_scans,
         stop_after = stop_after, slice_days = slice_days, half_life = half_life, beta = beta, min_mass = min_mass)
  } else {
    list(init = init)
  })
  params <- c(params, list(sweeps = sweeps, min_size = min_size, flex = flex, seed = seed, split = big))

  structure(list(obs = obs_table, variants = counts, params = params), class = "lineage_variants")
}

# The temporal variants of one lineage. `members` are the lineage's observations (indices into the
# observation ids, in data order); `obs_rows` lists each observation's data rows (from rows_by_obs()).
# Returns a list of index vectors, biggest variant first.
temporal_variants <- function(members, obs_rows, token, x, days, alpha, carry, base, split_merge,
                              split_near, split_scans, stop_after, slice_days, half_life, beta, min_mass, sweeps,
                              min_size, seed) {
  n <- length(members)
  if (n < 2 * min_size) return(list(members))

  # The lineage's rows, observation by observation in the lineage's order, so that tokens are numbered as
  # the JavaScript numbers them (sums in the sampler run in token order).
  rows <- unlist(obs_rows[members], use.names = FALSE)
  local <- rep.int(seq_along(members), lengths(obs_rows[members]))

  out <- dp_temporal_cpp(
    row_obs = local - 1L,
    row_key = token[rows],
    row_x = x[rows],
    n = n,
    y = rep(-1L, n),
    L = 0L,
    day = days[members],
    held_in = logical(0),
    flux_day = numeric(0),
    alpha = alpha,
    beta = beta,
    label_beta = 0.5,
    label_weight = 0,
    slice_days = slice_days,
    half_life = half_life,
    tight = carry,
    flux_tight = carry,
    flux_days = 21,
    min_mass = min_mass,
    sweeps = as.integer(sweeps),
    seed = seed,
    base_strength = base,
    split_merge = as.integer(split_merge),
    sm_scans = as.integer(split_scans),
    sm_near = split_near,
    stop_after = as.integer(stop_after),
    t0_in = NA_real_  # slices start on the lineage's earliest date
  )

  # Variants in order of their first observation, then biggest first (ties keep that order). Small ones
  # go to the biggest.
  found <- unname(split(members, factor(out$z, levels = unique(out$z))))
  found <- found[order(-lengths(found))]
  keep <- found[lengths(found) >= min_size]
  if (length(keep) == 0) return(list(members))
  for (g in found[lengths(found) < min_size]) keep[[1]] <- c(keep[[1]], g)
  keep[order(-lengths(keep))]
}

# Per-lineage item weights (see the Per-lineage item weights section): within each lineage in `groups`,
# multiply each row's weighted count by (1 - flex) + flex * H(p), p the share of the lineage's observations
# holding the row's token, then rescale so the lineage's total is unchanged. Rows of other observations
# are left alone.
flex_weights <- function(x, token, row_obs, count, groups, flex) {
  lineage_of <- integer(max(c(0L, row_obs), na.rm = TRUE))
  for (g in seq_along(groups)) lineage_of[groups[[g]]] <- g
  row_lineage <- lineage_of[row_obs]
  for (g in seq_along(groups)) {
    rows <- which(row_lineage == g & x > 0)
    if (length(rows) == 0) next
    held <- rows[count[rows] > 0]
    # Observations holding each token, once each.
    pairs <- unique(data.frame(t = token[held], o = row_obs[held], stringsAsFactors = FALSE))
    p <- table(pairs$t) / length(groups[[g]])
    q <- pmin(pmax(as.numeric(p[token[rows]]), 0), 1)
    q[is.na(q)] <- 0
    h <- ifelse(q <= 0 | q >= 1, 0, -(q * log2(q) + (1 - q) * log2(1 - q)))
    m <- (1 - flex) + flex * h
    total <- sum(x[rows])
    new <- sum(x[rows] * m)
    if (new <= 0) next
    x[rows] <- x[rows] * m * (total / new)
  }
  x
}

# The data rows of each observation (indices 1..n), each in data order.
rows_by_obs <- function(row_obs, n) {
  unname(split(seq_along(row_obs), factor(row_obs, levels = seq_len(n))))
}

# Day numbers of the observations, for the temporal variants: from `date` if given, else from the fit.
variant_days <- function(fit, date, ids) {
  if (is.null(date)) {
    known <- if (inherits(fit, "lineage_fit")) fit$obs else fit
    if (!("date" %in% names(known))) {
      stop("the temporal method needs `date` (or a `date` column in `fit`)", call. = FALSE)
    }
    dates <- known$date[match(ids, as.character(known$obs))]
  } else {
    dates <- per_obs(date, ids, "date")
  }
  dates <- tryCatch(
    as.Date(dates),
    error = function(e) stop("`date` must be dates or \"YYYY-MM-DD\" strings", call. = FALSE)
  )
  if (anyNA(dates)) stop("every observation needs a date", call. = FALSE)
  as.numeric(dates)
}

#' Promote distinct variants to lineages of their own
#'
#' Two lineages that share a big core can stay one lineage however the temporal model is tuned, because
#' the shared items outweigh the few that differ. Their variants still separate cleanly. `promote_variants()`
#' makes such a variant a lineage of its own when it and the lineage's biggest variant each have at least
#' `signature` *signature items* the other lacks.
#'
#' A signature item of variant A against variant B is one in at least `hi` of A's observations and at most
#' `lo` of B's. Only items that count in full are eligible: items whose item weight and part weight are
#' both 1. In a card game with the usual weights, those are the main-deck cards other than lands. Shares
#' count observations holding the item, not copies, so variants that differ only in how many copies they
#' hold are never promoted.
#'
#' @param variants A `lineage_variants` from [lineage_variants()], or a `lineage_fit` (or data frame
#'   with columns `obs` and `lineage`), in which case the pooled variants pass is run first with its
#'   default settings and `seed`. That is what the JavaScript implementation does, and what the
#'   promotion settings were chosen with.
#' @param data The data, as for [lineage_fit()].
#' @param item_weights,part_weights As for [lineage_fit()]; they decide which items can be signature
#'   items.
#' @param min_n A variant needs at least this many observations to be promoted.
#' @param signature Signature items each side needs.
#' @param hi,lo Shares that make an item a signature item (see Details).
#' @param seed Seed for the pooled variants pass, when `variants` is a fit.
#'
#' @return A list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `lineage` (with promoted variants given new ids, after
#'     the highest existing one) and `variant`.}
#'   \item{`offshoots`}{One row per promoted variant: `lineage` (its new id), `parent`, `variant` (its number
#'     in the parent), `n`, and list columns `signature` and `parent_signature`: data frames of the
#'     signature items of each side with `item`, `share` (in that variant) and `share_other`.}
#'   \item{`params`}{The settings.}
#' }
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' promote_variants(fit, sim$data, sim$item_weights, sim$part_weights)$offshoots
#' @export
promote_variants <- function(variants,
                             data,
                             item_weights = NULL,
                             part_weights = NULL,
                             min_n = 100,
                             signature = 5,
                             hi = 0.75,
                             lo = 0.15,
                             seed = 1) {
  if (!inherits(variants, "lineage_variants")) {
    variants <- lineage_variants(variants, data, item_weights, part_weights, method = "pooled",
                                 seed = seed)
  }
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  # Which items each observation holds in full (weight 1 for both item and part), once each.
  part <- row_parts(data)
  item <- as.character(data$item)
  full <- lookup_weight(part, part_weights) == 1 & lookup_weight(item, item_weights) == 1 &
    as.numeric(data$count) > 0
  held <- split(item[full], as.character(data$obs)[full])
  held <- lapply(held, unique)

  # Share of a set of observations that hold each item.
  shares <- function(obs_ids) {
    tab <- table(unlist(held[obs_ids], use.names = FALSE))
    stats::setNames(as.numeric(tab) / length(obs_ids), names(tab))
  }
  # Items in at least `hi` of one variant and at most `lo` of the other, most shared first.
  own <- function(a, b) {
    other <- ifelse(names(a) %in% names(b), b[names(a)], 0)
    keep <- a >= hi & other <= lo
    out <- data.frame(item = names(a)[keep], share = unname(a[keep]), share_other = unname(other[keep]),
                      stringsAsFactors = FALSE)
    out[order(-out$share, out$item, method = "radix"), , drop = FALSE]
  }

  obs <- variants$obs
  new_lineage <- obs$lineage
  next_id <- max(c(0L, obs$lineage), na.rm = TRUE) + 1L
  offshoots <- list()

  # Lineages in the order they were split: biggest first.
  for (k in variants$params$split) {
    in_k <- which(obs$lineage == k)
    n_variants <- max(obs$variant[in_k])
    if (n_variants < 2) next
    main_variant <- obs$obs[in_k[obs$variant[in_k] == 1]]
    main_shares <- shares(main_variant)

    for (b in 2:n_variants) {
      members <- in_k[obs$variant[in_k] == b]
      if (length(members) < min_n) next
      these <- shares(obs$obs[members])
      mine <- own(these, main_shares)
      theirs <- own(main_shares, these)
      if (nrow(mine) < signature || nrow(theirs) < signature) next

      new_lineage[members] <- next_id
      offshoots[[length(offshoots) + 1]] <- data.frame(
        lineage = next_id, parent = k, variant = b, n = length(members)
      )
      offshoots[[length(offshoots)]]$signature <- list(mine)
      offshoots[[length(offshoots)]]$parent_signature <- list(theirs)
      next_id <- next_id + 1L
    }
  }

  offshoot_table <- if (length(offshoots) > 0) {
    do.call(rbind, offshoots)
  } else {
    data.frame(lineage = integer(), parent = integer(), variant = integer(), n = integer())
  }

  list(
    obs = data.frame(obs = obs$obs, lineage = new_lineage, variant = obs$variant, stringsAsFactors = FALSE),
    offshoots = offshoot_table,
    params = list(min_n = min_n, signature = signature, hi = hi, lo = lo)
  )
}

#' @export
print.lineage_variants <- function(x, ...) {
  per_lineage <- tapply(x$variants$variant, x$variants$lineage, max)
  split <- per_lineage[per_lineage > 1]
  cat("Variants:", length(x$params$split), "lineages with", x$params$min_n, "or more observations;",
      length(split), "split, into", sum(split), "variants in all\n")
  invisible(x)
}

# The lineage of each observation, from a lineage_fit or a plain data frame.
lineage_table <- function(fit) {
  if (inherits(fit, "lineage_fit")) return(fit$obs[, c("obs", "lineage")])
  if (is.data.frame(fit) && all(c("obs", "lineage") %in% names(fit))) {
    return(data.frame(obs = as.character(fit$obs), lineage = as.integer(fit$lineage),
                      stringsAsFactors = FALSE))
  }
  stop("`fit` must be a lineage_fit or a data frame with columns obs and lineage", call. = FALSE)
}
