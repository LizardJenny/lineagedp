#' @export
print.lineage_fit <- function(x, ...) {
  p <- x$params
  n_lineages <- length(unique(stats::na.omit(x$obs$lineage)))

  cat("Temporal DP fit:", nrow(x$obs), "observations in", nrow(x$slices), "slices of",
      p$slice_days, "days,", n_lineages, "lineages\n")

  flux_note <- ""
  if (any(x$slices$flux)) {
    flux_note <- paste0("(", p$flux_carry, " in ", sum(x$slices$flux), " flux slices)")
  }
  label_note <- if (length(p$labels_used) > 0) paste(length(p$labels_used), "used") else "not used"
  cat("  carry", p$carry, flux_note, "| labels", label_note, "| seed", p$seed, "\n")

  if (!is.null(x$heldout)) {
    cat("  held out:", nrow(x$heldout), "observations, mean log predictive ahead",
        round(mean(x$heldout$ahead), 2), "within", round(mean(x$heldout$within), 2), "\n")
  }
  invisible(x)
}

#' Summarise the lineages of a fit
#'
#' @param fit A `lineage_fit`.
#' @param min_n Lineages with fewer observations are left out.
#'
#' @return A data frame with one row per lineage, biggest first: `lineage`, `n` (its observations),
#'   `first` and `last` (dates of its first and last observation), `slices` (how many slices it has
#'   observations in) and `label` (its most common label, if labels were given).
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
      lineage = integer(), n = integer(),
      first = as.Date(character()), last = as.Date(character()),
      slices = integer(), label = character()
    ))
  }

  one_row <- function(g) {
    labs <- unlist(strsplit(g$label[!is.na(g$label) & g$label != ""], "|", fixed = TRUE))
    data.frame(
      lineage = g$lineage[1],
      n = nrow(g),
      first = min(g$date),
      last = max(g$date),
      slices = length(unique(g$slice)),
      label = if (length(labs) > 0) names(which.max(table(labs))) else NA_character_,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, lapply(split(fitted, fitted$lineage), one_row))

  out <- out[out$n >= min_n, ]
  out <- out[order(-out$n, out$lineage), ]
  rownames(out) <- NULL
  out
}

#' Share of each lineage in each slice
#'
#' @param fit A `lineage_fit`.
#'
#' @return A matrix with one row per slice and one column per lineage: the lineage's share of the
#'   slice's fitted observations. Row names are the slices' first days. Empty slices are all zero.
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
  counts <- table(factor(fitted$slice, levels = fit$slices$slice), fitted$lineage)
  shares <- unclass(counts) / pmax(1, rowSums(counts))
  dimnames(shares) <- list(slice = as.character(fit$slices$from), lineage = colnames(counts))
  shares
}

#' Adjusted Rand index of two labellings
#'
#' Agreement between two partitions of the same items, corrected for chance (Hubert and Arabie, 1985).
#'
#' @param a,b Two vectors of labels for the same items. Items with `NA` in either are left out.
#'
#' @return The adjusted Rand index: 1 for the same grouping, about 0 for no better than chance. `NA`
#'   with fewer than two items.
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
  if (n < 2) return(NA_real_)

  both <- pairs(tab)
  in_a <- pairs(rowSums(tab))
  in_b <- pairs(colSums(tab))
  expected <- in_a * in_b / (n * (n - 1) / 2)

  # Both labellings trivial (everything together, or everything apart): call it perfect agreement
  # rather than 0/0.
  if (in_a == in_b && in_a == expected) return(1)

  (both - expected) / ((in_a + in_b) / 2 - expected)
}

#' Refit with several seeds and measure their agreement
#'
#' A fit is one run of a Gibbs sampler, so it depends on the seed. High agreement between seeds means
#' the lineages are a feature of the data rather than of one run.
#'
#' @param ... Arguments for [lineage_fit()], other than `seed`.
#' @param seeds The seeds.
#'
#' @return A list with `fits` (one `lineage_fit` per seed) and `agreement` (the matrix of adjusted Rand
#'   indices between the seeds' lineages).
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
#' `item_mix()` pools observations into item mixes: each item's share of the weighted copies, the scale
#' the model works on. `hellinger()` measures how far apart two mixes are, from 0 (the same) to 1 (no
#' item in common). Together they are handy for checking what a lineage holds, or how much it moved
#' between two dates.
#'
#' @param data A long data frame as for [lineage_fit()].
#' @param group Optional group of each row (for example the lineage of the row's observation): one mix
#'   per group. One entry per row of `data`.
#' @param item_weights,part_weights As for [lineage_fit()].
#'
#' @return `item_mix()`: a matrix with one row per group and one column per item (`"part: item"` when
#'   `data` has a `part` column), rows summing to 1. `hellinger()`: a number.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 4, obs_per_week = 20)
#' truth <- sim$info$lineage[match(sim$data$obs, sim$info$obs)]
#' m <- item_mix(sim$data, truth, sim$item_weights, sim$part_weights)
#' hellinger(m[1, ], m[2, ])
#' @export
item_mix <- function(data, group = NULL, item_weights = NULL, part_weights = NULL) {
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")
  x <- row_weights(data, item_weights, part_weights)

  key <- as.character(data$item)
  if ("part" %in% names(data)) key <- paste(data$part, data$item, sep = ": ")

  if (is.null(group)) group <- rep("all", nrow(data))
  stopifnot(length(group) == nrow(data))

  m <- tapply(x, list(group = as.character(group), item = key), sum, default = 0)
  m <- unclass(m)
  m / rowSums(m)
}

#' @rdname item_mix
#' @param p,q Two item mixes over the same items (rows of `item_mix()`).
#' @export
hellinger <- function(p, q) {
  stopifnot(length(p) == length(q))
  # max() guards against a tiny negative from rounding when p and q are the same.
  sqrt(max(0, 1 - sum(sqrt(p * q))))
}

#' Plot the lineages' shares over time
#'
#' One line per lineage, for the `top` biggest. Flux slices are marked on the time axis.
#'
#' @param x A `lineage_fit`.
#' @param top Number of lineages to draw (the biggest).
#' @param col Optional colours, one per drawn lineage.
#' @param ... Passed to [graphics::matplot()].
#'
#' @return `x`, invisibly.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 30)
#' plot(lineage_fit(sim$data, sim$info$date, sim$info$label))
#' @export
plot.lineage_fit <- function(x, top = 8, col = NULL, ...) {
  shares <- lineage_shares(x)
  summary <- lineages(x)

  keep <- as.character(utils::head(summary$lineage, top))
  m <- shares[, keep, drop = FALSE]

  labs <- summary$label[seq_along(keep)]
  legend_text <- ifelse(is.na(labs), paste("lineage", keep), paste0(labs, " (", keep, ")"))

  if (is.null(col)) {
    col <- grDevices::hcl.colors(max(2, length(keep)), "Dark 3")[seq_along(keep)]
  }

  at <- as.Date(rownames(shares))
  graphics::matplot(at, m, type = "l", lty = 1, lwd = 2, col = col,
                    xlab = "Slice starting", ylab = "Share of observations", xaxt = "n", ...)
  graphics::axis.Date(1, at = at[seq(1, length(at), length.out = min(6, length(at)))])

  flux_starts <- x$slices$from[x$slices$flux]
  if (length(flux_starts) > 0) graphics::rug(flux_starts, col = "grey40")

  graphics::legend("topright", legend = legend_text, col = col, lty = 1, lwd = 2, bty = "n",
                   cex = 0.75)
  invisible(x)
}
