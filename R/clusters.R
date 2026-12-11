#' A map of the observations, coloured by cluster
#'
#' Places every fitted observation on a plane so that observations with similar item mixes sit close
#' together, and colours them by lineage (or by variant within one lineage). It is the picture to look at
#' when asking whether the clusters are real: well-separated clouds, or one cloud cut in pieces.
#'
#' `cluster_map()` gives the coordinates; `plot_clusters()` draws them with base graphics, and is the same as
#' `plot(fit, "clusters", data = data)`. [autoplot.lineage_fit()] with `type = "clusters"` draws them with ggplot2.
#'
#' @section The map:
#' Each observation is its item mix ([item_mix()] with the fit's weights: each item's share of its weighted
#' copies). The map is the first two principal components of the square roots of these mixes, so distances
#' on it approximate Hellinger distances between observations, the scale [hellinger()] and the drift view
#' use. Items held by fewer than two of the mapped observations are left out, since they can't bring two
#' observations together. The axes show the share of variance each component explains.
#'
#' A map of a long fit mixes observations from far-apart dates, which a drifting lineage spreads out; pass
#' `slices` to map a window.
#'
#' @param fit A `lineage_fit`.
#' @param data The data the fit was made from, as for [lineage_fit()].
#' @param slices Optional slices to map (by default all). For example `tail(fit$slices$slice, 4)` for the
#'   last four.
#' @param variants Optional `lineage_variants`; with `lineage`, colour the lineage's observations by variant.
#' @param lineage With `variants`, the lineage to show by variant (by default the biggest split one). The
#'   other observations are drawn in grey.
#' @param item_weights,part_weights As for [lineage_fit()]. By default, the fit's own.
#' @param top Lineages to colour (the biggest among those mapped); the rest are grey.
#' @param col Optional colours, one per lineage or variant coloured.
#' @param labels Write each coloured group's name at its centre.
#' @param cex Point size.
#' @param main Title (by default it says what the colours are).
#' @param ... Passed to [graphics::plot()].
#'
#' @return `cluster_map()`: a data frame with one row per mapped observation: `obs`, `x`, `y`, `lineage`,
#'   `slice`, `date`, `label`, and `variant` with `variants`. Attribute `explained` holds the share of
#'   variance of each axis. `plot_clusters()`: `fit`, invisibly.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, offshoots = 6, seed = 1)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' head(cluster_map(fit, sim$data))
#' plot_clusters(fit, sim$data)
#' plot_clusters(fit, sim$data, slices = 7:10)
#' @export
cluster_map <- function(fit,
                        data,
                        slices = NULL,
                        variants = NULL,
                        item_weights = fit$params$item_weights,
                        part_weights = fit$params$part_weights) {
  stopifnot(inherits(fit, "lineage_fit"), is.data.frame(data))
  obs <- fit$obs[!is.na(fit$obs$lineage), ]
  if (!is.null(slices)) obs <- obs[obs$slice %in% slices, ]
  if (nrow(obs) < 3) stop("a map needs at least 3 fitted observations", call. = FALSE)

  rows <- as.character(data$obs) %in% obs$obs
  mix <- item_mix(data[rows, , drop = FALSE], as.character(data$obs[rows]), item_weights, part_weights)
  mix <- mix[obs$obs[obs$obs %in% rownames(mix)], , drop = FALSE]
  obs <- obs[match(rownames(mix), obs$obs), ]

  shared <- colSums(mix > 0) >= 2
  root <- sqrt(mix[, shared, drop = FALSE])
  pc <- stats::prcomp(root, center = TRUE, scale. = FALSE, rank. = 2)
  scores <- pc$x
  if (ncol(scores) < 2) scores <- cbind(scores, 0)
  # Fix the signs, so that the same data always gives the same picture: the biggest lineage on the right
  # and on top.
  big <- obs$lineage == as.integer(names(which.max(table(obs$lineage))))
  for (j in 1:2) if (mean(scores[big, j]) < 0) scores[, j] <- -scores[, j]

  out <- data.frame(
    obs = obs$obs,
    x = unname(scores[, 1]),
    y = unname(scores[, 2]),
    lineage = obs$lineage,
    slice = obs$slice,
    date = obs$date,
    label = obs$label,
    stringsAsFactors = FALSE
  )
  if (!is.null(variants)) {
    stopifnot(inherits(variants, "lineage_variants"))
    out$variant <- variants$obs$variant[match(out$obs, variants$obs$obs)]
  }
  variance <- pc$sdev^2
  attr(out, "explained") <- (variance / sum(variance))[1:2]
  rownames(out) <- NULL
  out
}

#' @rdname cluster_map
#' @export
plot_clusters <- function(fit,
                          data,
                          slices = NULL,
                          variants = NULL,
                          lineage = NULL,
                          top = 8,
                          col = NULL,
                          labels = TRUE,
                          cex = 0.7,
                          main = NULL,
                          ...) {
  m <- cluster_map(fit, data, slices = slices, variants = variants)
  g <- map_groups(fit, m, variants, lineage, top)
  if (is.null(col)) col <- lineage_colours(length(g$levels))
  colour <- c(stats::setNames(col, g$levels), other = "grey85")[g$group]
  explained <- attr(m, "explained")

  # Grey first, so the coloured groups are drawn on top.
  order_drawn <- order(g$group != "other")
  # Room around the points for the group names.
  pad <- function(v) range(v) + c(-0.12, 0.12) * diff(range(v))
  graphics::plot(m$x[order_drawn], m$y[order_drawn], pch = 16, cex = cex, col = colour[order_drawn],
                 xlim = pad(m$x), ylim = pad(m$y),
                 xlab = sprintf("Component 1 (%.0f%%)", 100 * explained[1]),
                 ylab = sprintf("Component 2 (%.0f%%)", 100 * explained[2]),
                 main = main %||% g$title, ...)
  if (labels && length(g$levels) > 0) {
    centre <- function(v) tapply(v[g$group != "other"], factor(g$group[g$group != "other"], g$levels), stats::median)
    graphics::text(centre(m$x), centre(m$y), g$levels, cex = 0.75, font = 2, pos = 3, offset = 0.6, xpd = NA)
  } else if (length(g$levels) > 0) {
    graphics::legend("topright", legend = g$levels, col = col, pch = 16, bty = "n", cex = 0.75)
  }
  invisible(fit)
}

# The colour group of each mapped observation: its lineage's name for the `top` biggest lineages (or its
# variant, for one lineage), "other" for the rest.
map_groups <- function(fit, m, variants, lineage, top) {
  if (!is.null(variants)) {
    lineage <- lineage %||% biggest_split(fit, variants)
    mine <- m$lineage == lineage
    levels <- paste("variant", sort(unique(m$variant[mine])))
    group <- ifelse(mine, paste("variant", m$variant), "other")
    title <- paste("Variants of", lineage_names(fit, lineage))
  } else {
    sizes <- sort(table(m$lineage), decreasing = TRUE)
    keep <- utils::head(as.integer(names(sizes)), top)
    keep <- keep[order(match(keep, lineages(fit)$lineage))]
    levels <- lineage_names(fit, keep)
    group <- ifelse(m$lineage %in% keep, lineage_names(fit, m$lineage), "other")
    title <- "Observations by lineage"
  }
  list(group = group, levels = levels, title = title)
}
