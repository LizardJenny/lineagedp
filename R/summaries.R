#' @export
print.lineage_fit <- function(x, ...) {
  p <- x$params
  n_lineages <- length(unique(stats::na.omit(x$obs$lineage)))

  cat(
    "Temporal DP fit:",
    nrow(x$obs),
    "observations in",
    nrow(x$slices),
    "slices of",
    p$slice_days,
    "days,",
    n_lineages,
    "lineages\n"
  )

  flux_note <- ""
  if (any(x$slices$flux)) {
    flux_note <- paste0(
      "(",
      p$flux_carry,
      " in ",
      sum(x$slices$flux),
      " flux slices)"
    )
  }
  label_note <- if (length(p$labels_used) > 0) {
    paste(length(p$labels_used), "used")
  } else {
    "not used"
  }
  cat(
    "  carry",
    p$carry,
    flux_note,
    "| labels",
    label_note,
    "| seed",
    p$seed,
    "\n"
  )

  if (!is.null(x$heldout)) {
    cat(
      "  held out:",
      nrow(x$heldout),
      "observations, mean log predictive ahead",
      round(mean(x$heldout$ahead), 2),
      "within",
      round(mean(x$heldout$within), 2),
      "\n"
    )
  }
  invisible(x)
}

#' Summarise the lineages of a fit
#'
#' @param fit A `lineage_fit`.
#' @param min_n Lineages with fewer observations are left out.
#'
#' @return A data frame with one row per lineage, biggest first: `lineage`, `n`
#'   (its observations), `first` and `last` (dates of its first and last
#'   observation), `slices` (how many slices it has observations in) and `label`
#'   (its most common label, if labels were given). A fit with `obs_weights`
#'   also gets `weight`, the summed weights of its observations. Rows are still
#'   ordered, and `min_n` still applied, by `n`.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label)
#' lineages(fit)
#' @export
lineages <- function(fit, min_n = 1) {
  stopifnot(inherits(fit, "lineage_fit"))
  fitted <- fit$obs[!is.na(fit$obs$lineage), ]

  if (nrow(fitted) == 0) {
    return(data.frame(
      lineage = integer(),
      n = integer(),
      first = as.Date(character()),
      last = as.Date(character()),
      slices = integer(),
      label = character()
    ))
  }

  one_row <- function(g) {
    labs <- unlist(strsplit(
      g$label[!is.na(g$label) & g$label != ""],
      "|",
      fixed = TRUE
    ))
    data.frame(
      lineage = g$lineage[1],
      n = nrow(g),
      first = min(g$date),
      last = max(g$date),
      slices = length(unique(g$slice)),
      label = if (length(labs) > 0) {
        names(which.max(table(labs)))
      } else {
        NA_character_
      },
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, lapply(split(fitted, fitted$lineage), one_row))
  if (!is.null(fitted[["weight"]])) {
    out$weight <- as.numeric(tapply(
      fitted[["weight"]],
      fitted$lineage,
      sum
    )[as.character(out$lineage)])
  }

  out <- out[out$n >= min_n, ]
  out <- out[order(-out$n, out$lineage), ]
  rownames(out) <- NULL
  out
}

#' Share of each lineage in each slice
#'
#' @param fit A `lineage_fit`.
#'
#' @return A matrix with one row per slice and one column per lineage: the
#'   lineage's share of the slice's fitted observations (of their summed
#'   weights, for a fit with `obs_weights`). Row names are the slices' first
#'   days. Empty slices are all zero.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label)
#' round(lineage_shares(fit), 2)
#' @export
lineage_shares <- function(fit) {
  stopifnot(inherits(fit, "lineage_fit"))
  fitted <- fit$obs[!is.na(fit$obs$lineage), ]

  # Factor levels keep empty slices as rows.
  sl <- factor(fitted$slice, levels = fit$slices$slice)
  if (is.null(fitted[["weight"]])) {
    counts <- table(sl, fitted$lineage)
    shares <- unclass(counts) / pmax(1, rowSums(counts))
  } else {
    counts <- tapply(
      fitted[["weight"]],
      list(sl, factor(fitted$lineage)),
      sum,
      default = 0
    )
    shares <- counts / ifelse(rowSums(counts) > 0, rowSums(counts), 1)
  }
  dimnames(shares) <- list(
    slice = as.character(fit$slices$from),
    lineage = colnames(counts)
  )
  shares
}

#' Adjusted Rand index of two labellings
#'
#' Agreement between two partitions of the same items, corrected for chance
#' (Hubert and Arabie, 1985).
#'
#' @param a,b Two vectors of labels for the same items. Items with `NA` in
#'   either are left out.
#'
#' @return The adjusted Rand index: 1 for the same grouping, about 0 for no
#'   better than chance. `NA` with fewer than two items.
#'
#' @examples
#' adjusted_rand(c(1, 1, 2, 2), c("x", "x", "y", "y"))
#' @export
adjusted_rand <- function(a, b) {
  stopifnot(length(a) == length(b))
  ok <- !is.na(a) & !is.na(b)
  tab <- table(a[ok], b[ok])

  pairs <- function(x) sum(x * (x - 1) / 2)
  n <- sum(tab)
  if (n < 2) {
    return(NA_real_)
  }

  both <- pairs(tab)
  in_a <- pairs(rowSums(tab))
  in_b <- pairs(colSums(tab))
  expected <- in_a * in_b / (n * (n - 1) / 2)

  # Both labellings trivial (everything together, or everything apart): call it
  # perfect agreement rather than 0/0.
  if (in_a == in_b && in_a == expected) {
    return(1)
  }

  (both - expected) / ((in_a + in_b) / 2 - expected)
}

#' Refit with several seeds and measure their agreement
#'
#' A fit is one run of a Gibbs sampler, so it depends on the seed. High
#' agreement between seeds means the lineages are a feature of the data rather
#' than of one run.
#'
#' @param ... Arguments for [lineage_fit()], other than `seed`.
#' @param seeds The seeds.
#'
#' @return A list with `fits` (one `lineage_fit` per seed) and `agreement` (the
#'   matrix of adjusted Rand indices between the seeds' lineages).
#'
#' @examples
#' sim <- simulate_lineages(weeks = 6, obs_per_week = 20)
#' lineage_seeds(sim$data, sim$info$date, sim$info$label, seeds = 1:3)$agreement
#' @export
lineage_seeds <- function(..., seeds = 1:10) {
  fits <- lapply(seeds, function(s) lineage_fit(..., seed = s))

  k <- length(seeds)
  agreement <- diag(1, k)
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      if (i < j) {
        ari <- adjusted_rand(fits[[i]]$obs$lineage, fits[[j]]$obs$lineage)
        agreement[i, j] <- ari
        agreement[j, i] <- ari
      }
    }
  }
  dimnames(agreement) <- list(seed = seeds, seed = seeds)

  list(fits = fits, agreement = agreement)
}

#' Item mixes and the Hellinger distance between them
#'
#' `item_mix()` pools observations into item mixes: each item's share of the
#' weighted copies, the scale the model works on. `hellinger()` measures how far
#' apart two mixes are, from 0 (the same) to 1 (no item in common). Together
#' they are handy for checking what a lineage holds, or how much it moved
#' between two dates.
#'
#' @param data A long data frame as for [lineage_fit()].
#' @param group Optional group of each row (for example the lineage of the row's
#'   observation): one mix per group. One entry per row of `data`.
#' @param item_weights,part_weights As for [lineage_fit()].
#'
#' @return `item_mix()`: a matrix with one row per group and one column per item
#'   (`"part: item"` when `data` has a `part` column), rows summing to 1.
#'   `hellinger()`: a number.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 4, obs_per_week = 20)
#' truth <- sim$info$lineage[match(sim$data$obs, sim$info$obs)]
#' m <- item_mix(sim$data, truth, sim$item_weights, sim$part_weights)
#' hellinger(m[1, ], m[2, ])
#' @export
item_mix <- function(
  data,
  group = NULL,
  item_weights = NULL,
  part_weights = NULL
) {
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")
  x <- row_weights(data, item_weights, part_weights)

  if (is.null(group)) {
    group <- rep("all", nrow(data))
  }
  stopifnot(length(group) == nrow(data))

  # As tapply(x, list(group = as.character(group), item = key), sum, default =
  # 0), key the item or "part: item", without a call to sum() per cell: the
  # same factors (levels, so the same rows and columns), and each cell's values
  # added in data order as sum() adds them (cell_sums_cpp), so every number is
  # the one tapply gives.
  g <- text_factor(group)
  k <- if ("part" %in% names(data)) {
    part_item_factor(data$part, data$item)
  } else {
    text_factor(data$item)
  }
  ng <- length(g$levels)
  nk <- length(k$levels)
  cell <- g$code + ng * (k$code - 1L)
  m <- array(
    cell_sums_cpp(cell, as.numeric(x), as.double(ng) * nk),
    dim = c(ng, nk),
    dimnames = list(group = g$levels, item = k$levels)
  )
  m / rowSums(m)
}

# The integer codes and the levels of factor(text(x)), with only the distinct
# values of x turned into text and sorted. Sorting text is slow, and a long
# data frame names the same few groups and items over and over, so this is
# most of the time item_mix() took in R. The levels are worked out the way
# factor() does it (distinct values in order of first appearance, then
# order()), so they are the same levels in the same order in every locale.
text_factor <- function(x, text = as.character) {
  distinct <- unique(x)
  labels <- text(distinct)
  levels <- unique(labels[order(labels)])
  levels <- levels[!is.na(levels)]
  list(code = match(labels, levels)[match(x, distinct)], levels = levels)
}

# As text_factor() for the keys paste(part, item, sep = ": "): each distinct
# pair of a part and an item is numbered, and only those are pasted.
part_item_factor <- function(part, item) {
  parts <- unique(part)
  items <- unique(item)
  n_items <- length(items)
  pair <- match(item, items) + n_items * (match(part, parts) - 1L)
  text_factor(pair, function(pair) {
    paste(
      parts[(pair - 1L) %/% n_items + 1L],
      items[(pair - 1L) %% n_items + 1L],
      sep = ": "
    )
  })
}

#' @rdname item_mix
#' @param p,q Two item mixes over the same items (rows of `item_mix()`).
#' @export
hellinger <- function(p, q) {
  stopifnot(length(p) == length(q))
  # Equal to sqrt(1 - sum(sqrt(p * q))) for mixes that each sum to 1, but
  # exactly 0 when p and q are the same: that form can leave a rounding residue
  # of about 1e-16 under the square root (1.5e-8 after it).
  sqrt(0.5 * sum((sqrt(p) - sqrt(q))^2))
}
