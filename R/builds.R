#' Split lineages into builds
#'
#' A lineage often holds a few distinct *builds*: versions that share the lineage's core but differ in a
#' handful of items (two decks on the same shell with different finishers, a malware family with two
#' payloads). `lineage_builds()` finds them by running a second Dirichlet process mixture inside each
#' lineage, with all its observations pooled over time.
#'
#' Each build's item mix has the prior Dirichlet(`carry` x the lineage's own item mix), so builds are
#' variations on their lineage rather than free clusters: `carry` sets how far a build may stray from
#' it. The lineages are fixed; observations only move between the builds of their own lineage.
#' Builds smaller than `min_size` are folded into the lineage's biggest build.
#'
#' The counts are tempered: every weighted copy counts `evidence` (0.25 by default), because copies in
#' one observation are not independent draws, and counting them in full splits lineages into builds too
#' readily.
#'
#' @param fit A `lineage_fit`, or a data frame with columns `obs` and `lineage`.
#' @param data The data the fit was made from, as for [lineage_fit()].
#' @param item_weights,part_weights As for [lineage_fit()]; use the same weights as the fit.
#' @param min_n Only lineages with at least this many observations are split.
#' @param alpha Concentration of the builds' Dirichlet process: how readily a new build opens.
#' @param carry Strength of the lineage's item mix as the prior of each build.
#' @param init Number of builds the sampler starts from (fewer in small lineages).
#' @param sweeps Gibbs sweeps per lineage.
#' @param min_size Builds with fewer observations are folded into the biggest.
#' @param evidence Every weighted copy counts this much.
#' @param seed Seed for the sampler.
#'
#' @return An object of class `lineage_builds`, a list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `lineage` and `build` (1 for the lineage's biggest
#'     build, 2 for the next, and so on; 1 for every observation of a lineage that isn't split; `NA`
#'     where the lineage is `NA`).}
#'   \item{`builds`}{One row per lineage and build: `lineage`, `build` and `n`.}
#'   \item{`params`}{The settings.}
#' }
#'
#' @seealso [promote_builds()] to make distinct builds lineages of their own.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' b <- lineage_builds(fit, sim$data, sim$item_weights, sim$part_weights)
#' b$builds
#' @export
lineage_builds <- function(fit,
                           data,
                           item_weights = NULL,
                           part_weights = NULL,
                           min_n = 40,
                           alpha = 0.5,
                           carry = 50,
                           init = 4,
                           sweeps = 30,
                           min_size = 5,
                           evidence = 0.25,
                           seed = 1) {
  lin <- lineage_table(fit)
  stopifnot(is.data.frame(data), all(c("obs", "item", "count") %in% names(data)))
  for (arg in c("alpha", "carry", "evidence")) {
    value <- get(arg)
    if (!(is.numeric(value) && length(value) == 1 && is.finite(value) && value > 0)) {
      stop("`", arg, "` must be one positive number", call. = FALSE)
    }
  }
  if (!(is.numeric(seed) && length(seed) == 1 && is.finite(seed) &&
        seed >= 0 && seed < 2^32 && seed == floor(seed))) {
    stop("`seed` must be a whole number from 0 to 2^32 - 1", call. = FALSE)
  }
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  ids <- unique(as.character(data$obs))
  lineage <- lin$lineage[match(ids, lin$obs)]

  # Lineages to split: big enough, biggest first, ties by lineage id. The sampler uses one random stream
  # across lineages, so this order is part of what a seed means.
  sizes <- table(lineage)
  big <- as.integer(names(sizes)[sizes >= min_n])
  big <- big[order(-as.integer(sizes[as.character(big)]), big)]
  groups <- lapply(big, function(k) which(lineage == k) - 1L)

  # Tempering multiplies after the weights, the order the JavaScript multiplies in.
  x <- row_weights(data, item_weights, part_weights) * evidence
  token <- paste(row_parts(data), as.character(data$item), sep = "\r")

  split <- split_builds_cpp(
    row_obs = match(as.character(data$obs), ids) - 1L,
    row_key = token,
    row_x = x,
    n = length(ids),
    groups = groups,
    alpha = alpha,
    tight = carry,
    init = as.integer(init),
    sweeps = as.integer(sweeps),
    min_size = as.integer(min_size),
    seed = seed
  )

  # Number builds within each lineage, biggest first. Lineages that weren't split are all build 1.
  build <- ifelse(is.na(lineage), NA_integer_, 1L)
  for (g in seq_along(split)) {
    members <- split[[g]]
    for (b in seq_along(members)) build[members[[b]] + 1L] <- b
  }

  obs_table <- data.frame(obs = ids, lineage = lineage, build = build, stringsAsFactors = FALSE)
  fitted <- obs_table[!is.na(obs_table$lineage), ]
  counts <- stats::aggregate(list(n = fitted$obs), by = list(build = fitted$build, lineage = fitted$lineage),
                             FUN = length)
  counts <- counts[order(counts$lineage, counts$build), c("lineage", "build", "n")]
  rownames(counts) <- NULL

  structure(
    list(
      obs = obs_table,
      builds = counts,
      params = list(item_weights = item_weights, part_weights = part_weights, min_n = min_n,
                    alpha = alpha, carry = carry, init = init, sweeps = sweeps, min_size = min_size,
                    evidence = evidence, seed = seed, split = big)
    ),
    class = "lineage_builds"
  )
}

#' Promote distinct builds to lineages of their own
#'
#' Two lineages that share a big core can stay one lineage however the temporal model is tuned, because
#' the shared items outweigh the few that differ. Their builds still separate cleanly. `promote_builds()`
#' makes such a build a lineage of its own when it and the lineage's biggest build each have at least
#' `signature` *signature items* the other lacks.
#'
#' A signature item of build A against build B is one in at least `hi` of A's observations and at most
#' `lo` of B's. Only items that count in full are eligible: items whose item weight and part weight are
#' both 1. In a card game with the usual weights, those are the main-deck cards other than lands. Shares
#' count observations holding the item, not copies, so builds that differ only in how many copies they
#' hold are never promoted.
#'
#' @param builds A `lineage_builds` from [lineage_builds()].
#' @param data The data, as for [lineage_fit()].
#' @param item_weights,part_weights As for [lineage_fit()]; they decide which items can be signature
#'   items.
#' @param min_n A build needs at least this many observations to be promoted.
#' @param signature Signature items each side needs.
#' @param hi,lo Shares that make an item a signature item (see Details).
#'
#' @return A list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `lineage` (with promoted builds given new ids, after
#'     the highest existing one) and `build`.}
#'   \item{`offshoots`}{One row per promoted build: `lineage` (its new id), `parent`, `build` (its number
#'     in the parent), `n`, and list columns `signature` and `parent_signature`: data frames of the
#'     signature items of each side with `item`, `share` (in that build) and `share_other`.}
#'   \item{`params`}{The settings.}
#' }
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' b <- lineage_builds(fit, sim$data, sim$item_weights, sim$part_weights)
#' promote_builds(b, sim$data, sim$item_weights, sim$part_weights)$offshoots
#' @export
promote_builds <- function(builds,
                           data,
                           item_weights = NULL,
                           part_weights = NULL,
                           min_n = 100,
                           signature = 5,
                           hi = 0.75,
                           lo = 0.15) {
  stopifnot(inherits(builds, "lineage_builds"))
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
  # Items in at least `hi` of one build and at most `lo` of the other, most shared first.
  own <- function(a, b) {
    other <- ifelse(names(a) %in% names(b), b[names(a)], 0)
    keep <- a >= hi & other <= lo
    out <- data.frame(item = names(a)[keep], share = unname(a[keep]), share_other = unname(other[keep]),
                      stringsAsFactors = FALSE)
    out[order(-out$share, out$item, method = "radix"), , drop = FALSE]
  }

  obs <- builds$obs
  new_lineage <- obs$lineage
  next_id <- max(c(0L, obs$lineage), na.rm = TRUE) + 1L
  offshoots <- list()

  # Lineages in the order they were split: biggest first.
  for (k in builds$params$split) {
    in_k <- which(obs$lineage == k)
    n_builds <- max(obs$build[in_k])
    if (n_builds < 2) next
    main_build <- obs$obs[in_k[obs$build[in_k] == 1]]
    main_shares <- shares(main_build)

    for (b in 2:n_builds) {
      members <- in_k[obs$build[in_k] == b]
      if (length(members) < min_n) next
      these <- shares(obs$obs[members])
      mine <- own(these, main_shares)
      theirs <- own(main_shares, these)
      if (nrow(mine) < signature || nrow(theirs) < signature) next

      new_lineage[members] <- next_id
      offshoots[[length(offshoots) + 1]] <- data.frame(
        lineage = next_id, parent = k, build = b, n = length(members)
      )
      offshoots[[length(offshoots)]]$signature <- list(mine)
      offshoots[[length(offshoots)]]$parent_signature <- list(theirs)
      next_id <- next_id + 1L
    }
  }

  offshoot_table <- if (length(offshoots) > 0) {
    do.call(rbind, offshoots)
  } else {
    data.frame(lineage = integer(), parent = integer(), build = integer(), n = integer())
  }

  list(
    obs = data.frame(obs = obs$obs, lineage = new_lineage, build = obs$build, stringsAsFactors = FALSE),
    offshoots = offshoot_table,
    params = list(min_n = min_n, signature = signature, hi = hi, lo = lo)
  )
}

#' @export
print.lineage_builds <- function(x, ...) {
  per_lineage <- tapply(x$builds$build, x$builds$lineage, max)
  split <- per_lineage[per_lineage > 1]
  cat("Builds:", length(x$params$split), "lineages with", x$params$min_n, "or more observations;",
      length(split), "split, into", sum(split), "builds in all\n")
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
