#' Signature items, item drift and variant shares
#'
#' Tables behind the item plots of a fit.
#'
#' `signature_items()` finds the items that set a group apart: held by many of
#' its observations and few of the others'. Groups are lineages, or with
#' `variants` the variants (builds) of each lineage, which are then set against
#' the other variants of the same lineage. An item is *held* by an observation
#' if it has a positive count there; as in the split guard of [lineage_fit()],
#' items and parts given a weight below 1 are left out, since they are in most
#' observations whatever their lineage.
#'
#' `item_drift()` follows one lineage's item mix (as [item_mix()]) slice by
#' slice, and its Hellinger distance from its first slice and from the slice
#' before.
#'
#' `variant_shares()` is the share of each variant in each slice of one lineage.
#'
#' @param fit A `lineage_fit`.
#' @param data The data the fit was made from, as for [lineage_fit()].
#' @param variants Optional `lineage_variants` (from [lineage_variants()]) for
#'   signature items of variants.
#' @param top Items per group (`signature_items()`), or items in the returned
#'   mix (`item_drift()`, the items with the largest share at any slice).
#' @param lineages Optional lineage ids to keep. By default, every lineage with
#'   `min_n` or more observations.
#' @param min_n Smallest group (observations) to describe.
#' @param item_weights,part_weights As for [lineage_fit()]. By default, the
#'   fit's own.
#' @param lineage One lineage id.
#'
#' @return `signature_items()`: a data frame with one row per group and item,
#'   best first within each group: `lineage`, `variant` (with `variants`),
#'   `item` (`"part: item"` when the items kept are in more than one part),
#'   `share` (of the group's observations holding it), `others` (of the other
#'   observations holding it) and `score` (`share - others`). Only items with a
#'   positive score are kept.
#'
#'   `item_drift()`: a list with `mix` (a matrix with one row per slice the
#'   lineage has observations in and one column per item, the `top` items; rows
#'   are slices' first days), `from_first` and `from_last` (the Hellinger
#'   distances, over all items, per slice; `NA` for the first slice), and `n`
#'   (observations per slice).
#'
#'   `variant_shares()`: a matrix with one row per slice (row names are the
#'   slices' first days) and one column per variant of the lineage: the
#'   variant's share of the lineage's observations that slice (zero where the
#'   lineage has none). Attribute `n` holds the lineage's observations per
#'   slice.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' head(signature_items(fit, sim$data, top = 3))
#' drift <- item_drift(fit, sim$data, lineage = lineages(fit)$lineage[1])
#' round(drift$from_first, 2)
#' v <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights)
#' round(variant_shares(fit, v, lineage = lineages(fit)$lineage[1]), 2)
#' @name signature_items
NULL

#' @rdname signature_items
#' @export
signature_items <- function(
  fit,
  data,
  variants = NULL,
  top = 10,
  lineages = NULL,
  min_n = 5,
  item_weights = fit$params$item_weights,
  part_weights = fit$params$part_weights
) {
  stopifnot(inherits(fit, "lineage_fit"), is.data.frame(data))
  obs <- fit$obs[!is.na(fit$obs$lineage), c("obs", "lineage")]
  if (!is.null(variants)) {
    stopifnot(inherits(variants, "lineage_variants"))
    obs$variant <- variants$obs$variant[match(obs$obs, variants$obs$obs)]
    obs <- obs[!is.na(obs$variant), ]
  }

  held <- held_items(data, item_weights, part_weights)
  held <- held[held$obs %in% obs$obs, ]
  row <- match(held$obs, obs$obs)

  # Groups and the observations each is set against: other lineages, or other
  # variants of the lineage.
  if (is.null(variants)) {
    group <- as.character(obs$lineage)
    pool <- rep("all", nrow(obs))
  } else {
    group <- paste(obs$lineage, obs$variant)
    pool <- as.character(obs$lineage)
  }
  sizes <- table(group)
  pool_sizes <- table(pool)
  big <- names(sizes)[sizes >= min_n]
  if (!is.null(lineages)) {
    big <- big[obs$lineage[match(big, group)] %in% lineages]
  }

  counts <- unclass(table(factor(group[row], levels = names(sizes)), held$key))
  out <- list()
  for (g in big) {
    p <- pool[match(g, group)]
    in_pool <- names(sizes)[pool[match(names(sizes), group)] == p]
    n_in <- sizes[[g]]
    n_out <- pool_sizes[[p]] - n_in
    if (n_out == 0 && !is.null(variants)) {
      next
    } # a lineage that is one variant has nothing to set apart
    share <- counts[g, ] / n_in
    others <- if (n_out > 0) {
      (colSums(counts[in_pool, , drop = FALSE]) - counts[g, ]) / n_out
    } else {
      0 * share
    }
    score <- share - others
    best <- order(-score, -share, names(score))
    best <- best[score[best] > 0][seq_len(min(top, sum(score > 0)))]
    if (length(best) == 0) {
      next
    }
    first <- match(g, group)
    out[[g]] <- data.frame(
      lineage = obs$lineage[first],
      variant = if (is.null(variants)) NA_integer_ else obs$variant[first],
      item = names(score)[best],
      share = unname(share[best]),
      others = unname(others[best]),
      score = unname(score[best]),
      stringsAsFactors = FALSE
    )
  }

  if (length(out) == 0) {
    out <- data.frame(
      lineage = integer(),
      variant = integer(),
      item = character(),
      share = numeric(),
      others = numeric(),
      score = numeric(),
      stringsAsFactors = FALSE
    )
  } else {
    out <- do.call(rbind, out)
  }
  # Order groups as lineages() does (biggest first), then variant.
  rank <- match(out$lineage, lineages(fit)$lineage)
  out <- out[order(rank, out$variant, -out$score), ]
  if (is.null(variants)) {
    out$variant <- NULL
  }
  rownames(out) <- NULL
  out
}

#' @rdname signature_items
#' @export
item_drift <- function(
  fit,
  data,
  lineage,
  top = 15,
  item_weights = fit$params$item_weights,
  part_weights = fit$params$part_weights
) {
  stopifnot(
    inherits(fit, "lineage_fit"),
    is.data.frame(data),
    length(lineage) == 1
  )
  mine <- fit$obs[!is.na(fit$obs$lineage) & fit$obs$lineage == lineage, ]
  if (nrow(mine) == 0) {
    stop("lineage ", lineage, " has no observations", call. = FALSE)
  }

  rows <- as.character(data$obs) %in% mine$obs
  slice <- mine$slice[match(as.character(data$obs[rows]), mine$obs)]
  mix <- item_mix(
    data[rows, , drop = FALSE],
    sprintf("%06d", slice),
    item_weights,
    part_weights
  )
  slices <- as.integer(rownames(mix))
  rownames(mix) <- as.character(fit$slices$from[slices])

  dist_to <- function(i, j) {
    if (is.na(j)) NA_real_ else hellinger(mix[i, ], mix[j, ])
  }
  k <- nrow(mix)
  from_first <- c(
    NA_real_,
    vapply(seq_len(k)[-1], function(i) dist_to(i, 1), numeric(1))
  )
  from_last <- c(
    NA_real_,
    vapply(seq_len(k)[-1], function(i) dist_to(i, i - 1), numeric(1))
  )
  names(from_first) <- names(from_last) <- rownames(mix)

  peak <- apply(mix, 2, max)
  keep <- order(-peak, colnames(mix))[seq_len(min(top, ncol(mix)))]
  n <- as.vector(table(factor(mine$slice, levels = slices)))
  names(n) <- rownames(mix)

  list(
    mix = mix[, keep, drop = FALSE],
    from_first = from_first,
    from_last = from_last,
    n = n
  )
}

#' @rdname signature_items
#' @export
variant_shares <- function(fit, variants, lineage) {
  stopifnot(
    inherits(fit, "lineage_fit"),
    inherits(variants, "lineage_variants"),
    length(lineage) == 1
  )
  mine <- fit$obs[
    !is.na(fit$obs$lineage) & fit$obs$lineage == lineage,
    c("obs", "slice")
  ]
  if (nrow(mine) == 0) {
    stop("lineage ", lineage, " has no observations", call. = FALSE)
  }
  mine$variant <- variants$obs$variant[match(mine$obs, variants$obs$obs)]
  mine$variant[is.na(mine$variant)] <- 1L

  counts <- unclass(table(
    factor(mine$slice, levels = fit$slices$slice),
    mine$variant
  ))
  n <- rowSums(counts)
  shares <- counts / pmax(1, n)
  dimnames(shares) <- list(
    slice = as.character(fit$slices$from),
    variant = colnames(counts)
  )
  attr(shares, "n") <- unname(n)
  shares
}

# Distinct items held by each observation (positive count), leaving out items
# and parts weighted below 1.
held_items <- function(data, item_weights = NULL, part_weights = NULL) {
  item <- as.character(data$item)
  part <- row_parts(data)
  drop <- data$count <= 0 |
    lookup_weight(item, item_weights) < 1 |
    lookup_weight(part, part_weights) < 1
  # Name items by part only when the kept items are in more than one part.
  several <- "part" %in% names(data) && length(unique(part[!drop])) > 1
  key <- if (several) paste(part, item, sep = ": ") else item
  out <- data.frame(
    obs = as.character(data$obs),
    key = key,
    stringsAsFactors = FALSE
  )[!drop, ]
  out[!duplicated(out), ]
}
