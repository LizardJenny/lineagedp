#' Plot a fit
#'
#' Draws one of several views of a `lineage_fit` with base graphics.
#' [autoplot.lineage_fit()] draws the same views with ggplot2.
#'
#' @section Views:
#' \describe{
#'   \item{`"shares"`}{Each lineage's share of each slice's observations, for
#'     the `top` biggest (`style = "lines"`, the default, or `"stacked"`, where
#'     the rest are pooled as "other"). Flux slices are marked on the time
#'     axis.}
#'   \item{`"timeline"`}{One row per lineage (the `top` biggest): a bar over the
#'     slices it has observations in, with births, splits (an arrow from the
#'     parent), offshoots (a dotted arrow from the lineage it looks like),
#'     merges, returns and deaths marked, as found by [lineage_events()]. Splits
#'     are the sampler's own (with `split_merge`); offshoots are inferred.
#'     `data` is optional; with it, offshoots are found by item mix.}
#'   \item{`"flow"`}{The births, splits, merges and deaths of lineages as a
#'     flow: each of the `top` biggest lineages is a band as wide as its
#'     observations in each slice (their summed weights, and the heaviest
#'     lineages, for a fit with `obs_weights`), stacked by descent, so a lineage
#'     that split or branched off from another grows out of its parent's edge
#'     and a lineage that dies narrows to nothing. The rest are pooled as
#'     "other" at the bottom. Births, splits, offshoots, returns and deaths are
#'     marked where the band starts or ends, and merges are dashed arrows into
#'     the lineage joined (from [lineage_events()]). `data` is optional, as for
#'     `"timeline"`.}
#'   \item{`"variants"`}{The share of each variant (build) of one lineage in
#'     each slice, stacked. Needs `variants` from [lineage_variants()].}
#'   \item{`"signature"`}{The signature items of the `top` biggest lineages (or,
#'     with `variants`, of the variants of `lineage`): the share of the group's
#'     observations holding each item, against the share of the others'. Needs
#'     `data`. See [signature_items()].}
#'   \item{`"drift"`}{One lineage's item mix slice by slice as a heat map, its
#'     biggest items, with its distance from its first slice below. Needs
#'     `data`. See [item_drift()].}
#'   \item{`"diagnostics"`}{Four panels per slice: observations, lineages with
#'     observations (and new ones), the share of observations in the biggest
#'     lineage and in lineages smaller than `min_n`, and the held-out log
#'     predictive scores if the fit has a `holdout`. See [slice_diagnostics()].}
#'   \item{`"clusters"`}{A map of the observations, one point each, placed by
#'     item mix and coloured by lineage (the `top` biggest), or with `variants`
#'     by variant within `lineage`. Needs `data`; pass `slices` (through `...`)
#'     to map a window. See [cluster_map()].}
#'   \item{`"labels"`}{A heat map of the lineages against the labels of their
#'     observations: which labels a lineage takes in and which it cuts in two.
#'     Pass `labels` (through `...`) for labels the fit didn't see. See
#'     [plot_labels()].} }
#'
#' @param x A `lineage_fit`.
#' @param type The view; see the Views section.
#' @param data The data the fit was made from, as for [lineage_fit()]; needed
#'   for `"signature"`, `"drift"` and `"clusters"`, optional for `"timeline"`
#'   and `"flow"`.
#' @param variants A `lineage_variants`, for `"variants"` (needed), and
#'   `"signature"` and `"clusters"` (optional).
#' @param lineage A lineage id, for `"variants"`, `"drift"`, and `"signature"`
#'   and `"clusters"` with `variants`. By default, the biggest lineage; for the
#'   views of variants, the biggest lineage split into more than one.
#' @param top Lineages to draw (`"shares"`, `"timeline"`, `"flow"`,
#'   `"signature"`, `"clusters"`), or items (`"drift"`).
#' @param style `"lines"` or `"stacked"`, for `"shares"`.
#' @param col Optional colours, one per lineage or variant drawn (for `"flow"`,
#'   from the bottom band up, not counting "other").
#' @param min_n Smallest lineage counted as one, for `"timeline"`, `"flow"`,
#'   `"signature"` and `"diagnostics"`.
#' @param ... Passed on to the main plotting call.
#'
#' @return `x`, invisibly.
#'
#' @seealso [autoplot.lineage_fit()], [lineage_events()], [signature_items()],
#'   [item_drift()], [variant_shares()], [slice_diagnostics()], [cluster_map()],
#'   [plot_seeds()].
#'
#' @examples
#' sim <- simulate_lineages(
#'   weeks = 12,
#'   obs_per_week = 40,
#'   offshoots = 6,
#'   seed = 1
#' )
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' plot(fit)
#' plot(fit, style = "stacked")
#' plot(fit, "timeline", data = sim$data)
#' plot(fit, "flow", data = sim$data)
#' plot(fit, "signature", data = sim$data, top = 4)
#' plot(fit, "drift", data = sim$data)
#' plot(fit, "diagnostics")
#' plot(fit, "clusters", data = sim$data)
#' plot(fit, "labels")
#' v <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights)
#' plot(fit, "variants", variants = v)
#' @export
plot.lineage_fit <- function(
  x,
  type = c(
    "shares",
    "timeline",
    "flow",
    "variants",
    "signature",
    "drift",
    "diagnostics",
    "clusters",
    "labels"
  ),
  data = NULL,
  variants = NULL,
  lineage = NULL,
  top = NULL,
  style = c("lines", "stacked"),
  col = NULL,
  min_n = 5,
  ...
) {
  type <- match.arg(type)
  style <- match.arg(style)
  switch(
    type,
    shares = plot_shares(x, top = top %||% 8, style = style, col = col, ...),
    timeline = plot_timeline(
      x,
      data = data,
      top = top %||% 15,
      col = col,
      min_n = min_n,
      ...
    ),
    flow = plot_flow(
      x,
      data = data,
      top = top %||% 12,
      col = col,
      min_n = min_n,
      ...
    ),
    variants = plot_variants(
      x,
      variants = need(variants, "variants", type),
      lineage = lineage %||% biggest_split(x, variants),
      col = col,
      ...
    ),
    signature = plot_signature(
      x,
      data = need(data, "data", type),
      variants = variants,
      lineage = lineage,
      top = top %||% 4,
      min_n = min_n,
      ...
    ),
    drift = plot_drift(
      x,
      data = need(data, "data", type),
      lineage = lineage %||% biggest_lineage(x),
      top = top %||% 15,
      ...
    ),
    diagnostics = plot_diagnostics(x, min_n = min_n, ...),
    clusters = plot_clusters(
      x,
      need(data, "data", type),
      variants = variants,
      lineage = lineage,
      top = top %||% 8,
      col = col,
      ...
    ),
    labels = plot_labels(x, ...)
  )
  invisible(x)
}

#' Per-slice diagnostics of a fit
#'
#' @param fit A `lineage_fit`.
#' @param min_n Lineages with fewer observations (over the whole fit) count as
#'   small.
#'
#' @return A data frame with one row per slice: `slice`, `from`, `n`
#'   (observations fitted), `flux`, `lineages` (lineages with observations),
#'   `new` (lineages seen for the first time), `top_share` (share of the slice's
#'   observations in its biggest lineage), `small_share` (share in lineages with
#'   fewer than `min_n` observations), and, for a fit with `holdout`, `ahead`
#'   and `within` (mean log predictive of the slice's held-out observations;
#'   `NA` where it has none).
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30)
#' slice_diagnostics(lineage_fit(sim$data, sim$info$date, sim$info$label))
#' @export
slice_diagnostics <- function(fit, min_n = 5) {
  stopifnot(inherits(fit, "lineage_fit"))
  obs <- fit$obs[!is.na(fit$obs$lineage), ]
  levels <- fit$slices$slice
  sizes <- table(obs$lineage)
  small <- as.integer(names(sizes)[sizes < min_n])
  first <- tapply(obs$slice, obs$lineage, min)

  per_slice <- split(obs$lineage, factor(obs$slice, levels = levels))
  out <- data.frame(
    slice = levels,
    from = fit$slices$from,
    n = fit$slices$n,
    flux = fit$slices$flux,
    lineages = vapply(per_slice, function(l) length(unique(l)), integer(1)),
    new = as.vector(table(factor(first, levels = levels))),
    top_share = vapply(
      per_slice,
      function(l) if (length(l)) max(table(l)) / length(l) else NA_real_,
      numeric(1)
    ),
    small_share = vapply(
      per_slice,
      function(l) if (length(l)) mean(l %in% small) else NA_real_,
      numeric(1)
    )
  )
  if (!is.null(fit$heldout)) {
    slice <- fit$obs$slice[match(fit$heldout$obs, fit$obs$obs)]
    slice <- factor(slice, levels = levels)
    out$ahead <- as.vector(tapply(fit$heldout$ahead, slice, mean))
    out$within <- as.vector(tapply(fit$heldout$within, slice, mean))
  }
  rownames(out) <- NULL
  out
}

#' Plot the agreement between seeds
#'
#' A heat map of the adjusted Rand index between each pair of seeds' lineages,
#' from [lineage_seeds()].
#'
#' @param runs The value of [lineage_seeds()].
#' @param col Colours for the heat map, from low to high agreement.
#' @param ... Passed to [graphics::image()].
#'
#' @return `runs`, invisibly.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 6, obs_per_week = 20)
#' plot_seeds(lineage_seeds(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   seeds = 1:3
#' ))
#' @export
plot_seeds <- function(
  runs,
  col = grDevices::hcl.colors(20, "Blues 3", rev = TRUE),
  ...
) {
  stopifnot(is.list(runs), is.matrix(runs$agreement))
  a <- runs$agreement
  k <- nrow(a)
  n_lin <- vapply(
    runs$fits,
    function(f) length(unique(stats::na.omit(f$obs$lineage))),
    integer(1)
  )
  off <- a[upper.tri(a)]

  graphics::image(
    seq_len(k),
    seq_len(k),
    a,
    zlim = c(min(0, off, na.rm = TRUE), 1),
    col = col,
    axes = FALSE,
    xlab = "Seed",
    ylab = "Seed",
    main = sprintf(
      "Seed agreement (ARI): mean %.3f, min %.3f",
      mean(off, na.rm = TRUE),
      min(off, na.rm = TRUE)
    ),
    ...
  )
  graphics::axis(1, at = seq_len(k), labels = rownames(a))
  graphics::axis(
    2,
    at = seq_len(k),
    labels = paste0(rownames(a), " (", n_lin, ")"),
    las = 1,
    cex.axis = 0.8
  )
  cells <- expand.grid(i = seq_len(k), j = seq_len(k))
  graphics::text(
    cells$i,
    cells$j,
    sprintf("%.2f", a[cbind(cells$i, cells$j)]),
    cex = 0.7
  )
  graphics::box()
  invisible(runs)
}

# ---- The views --------------------------------------------------------------

plot_shares <- function(x, top, style, col, ...) {
  m <- top_shares(x, top, other = style == "stacked")
  if (is.null(col)) {
    col <- lineage_colours(ncol(m), other = style == "stacked")
  }
  at <- as.Date(rownames(m))

  if (style == "lines") {
    graphics::matplot(
      at,
      m,
      type = "l",
      lty = 1,
      lwd = 2,
      col = col,
      xlab = "Slice starting",
      ylab = "Share of observations",
      xaxt = "n",
      ...
    )
  } else {
    stacked_area(at, m, col, ylab = "Share of observations", ...)
  }
  date_axis(at)
  flux_starts <- x$slices$from[x$slices$flux]
  if (length(flux_starts) > 0) {
    graphics::rug(flux_starts, col = "grey40")
  }
  graphics::legend(
    "topright",
    legend = colnames(m),
    col = col,
    lty = 1,
    lwd = if (style == "lines") 2 else 8,
    bty = "n",
    cex = 0.75
  )
}

plot_timeline <- function(x, data, top, col, min_n, ...) {
  tl <- timeline_table(x, data, top, min_n)
  runs <- tl$runs
  ev <- tl$events
  ids <- tl$lineages
  if (is.null(col)) {
    col <- lineage_colours(length(ids))
  }
  y <- stats::setNames(rev(seq_along(ids)), ids)
  days <- x$params$slice_days

  xlim <- range(x$slices$from) + c(0, days)
  old <- graphics::par(mar = pmax(graphics::par("mar"), c(5, 9, 3, 1)))
  on.exit(graphics::par(old))
  graphics::plot(
    NA,
    xlim = xlim,
    ylim = c(0.5, length(ids) + 0.5),
    xaxt = "n",
    yaxt = "n",
    xlab = "Slice starting",
    ylab = "",
    ...
  )
  date_axis(x$slices$from)
  graphics::axis(2, at = y, labels = tl$names, las = 1, cex.axis = 0.75)
  flux_starts <- x$slices$from[x$slices$flux]
  if (length(flux_starts) > 0) {
    graphics::rect(
      flux_starts,
      0,
      flux_starts + days,
      length(ids) + 1,
      col = "grey92",
      border = NA
    )
  }

  ci <- stats::setNames(col, ids)
  graphics::rect(
    runs$start,
    y[as.character(runs$lineage)] - 0.3,
    runs$end,
    y[as.character(runs$lineage)] + 0.3,
    col = ci[as.character(runs$lineage)],
    border = NA
  )

  link <- ev[
    ev$event %in%
      c("split", "offshoot", "merge") &
      !is.na(ev$other) &
      as.character(ev$other) %in% ids,
  ]
  if (nrow(link) > 0) {
    # from the parent to the new lineage; a merge from the merged to its new
    # home
    down <- link$event != "merge"
    graphics::arrows(
      link$date,
      y[as.character(ifelse(down, link$other, link$lineage))],
      link$date,
      y[as.character(ifelse(down, link$lineage, link$other))],
      length = 0.06,
      lty = c(split = 1, offshoot = 3, merge = 2)[link$event],
      col = "grey20"
    )
  }
  pch <- c(
    birth = 16,
    split = 17,
    offshoot = 2,
    `return` = 1,
    merge = 15,
    death = 4
  )
  marks <- ev[ev$event %in% names(pch), ]
  graphics::points(
    marks$date + ifelse(marks$event == "death", days, 0),
    y[as.character(marks$lineage)],
    pch = pch[marks$event],
    cex = 0.9
  )
  graphics::legend(
    "bottom",
    inset = c(0, 1),
    legend = names(pch),
    pch = pch,
    bty = "n",
    cex = 0.75,
    horiz = TRUE,
    xpd = TRUE
  )
}

plot_variants <- function(x, variants, lineage, col, ...) {
  m <- variant_shares(x, variants, lineage)
  n <- attr(m, "n")
  live <- which(n > 0)
  m <- m[min(live):max(live), , drop = FALSE]
  if (is.null(col)) {
    col <- lineage_colours(ncol(m))
  }
  at <- as.Date(rownames(m))
  stacked_area(
    at,
    m,
    col,
    ylab = "Share of the lineage's observations",
    main = paste("Variants of", lineage_names(x, lineage)),
    ...
  )
  date_axis(at)
  graphics::legend(
    "topright",
    legend = paste("variant", colnames(m)),
    col = col,
    lwd = 8,
    bty = "n",
    cex = 0.75
  )
}

plot_signature <- function(
  x,
  data,
  variants,
  lineage,
  top,
  min_n,
  items = 8,
  ...
) {
  if (!is.null(variants)) {
    lineage <- lineage %||% biggest_split(x, variants)
    sig <- signature_items(
      x,
      data,
      variants,
      top = items,
      lineages = lineage,
      min_n = min_n
    )
    groups <- unique(sig$variant)
    titles <- paste0(lineage_names(x, lineage), ", variant ", groups)
    pick <- function(g) sig[sig$variant == g, ]
  } else {
    keep <- utils::head(lineages(x, min_n = min_n)$lineage, top)
    sig <- signature_items(x, data, top = items, lineages = keep, min_n = min_n)
    groups <- unique(sig$lineage)
    titles <- lineage_names(x, groups)
    pick <- function(g) sig[sig$lineage == g, ]
  }
  if (length(groups) == 0) {
    graphics::plot.new()
    graphics::title(main = "No signature items")
    return(invisible())
  }

  rows <- ceiling(length(groups) / 2)
  old <- graphics::par(
    mfrow = c(rows, min(2, length(groups))),
    mar = c(3, 10, 2, 1)
  )
  on.exit(graphics::par(old))
  for (i in seq_along(groups)) {
    s <- pick(groups[i])
    s <- s[rev(seq_len(nrow(s))), ]
    graphics::barplot(
      rbind(s$others, s$share - s$others),
      horiz = TRUE,
      names.arg = s$item,
      las = 1,
      xlim = c(0, 1),
      col = c("grey75", "steelblue"),
      border = NA,
      cex.names = 0.7,
      main = titles[i],
      cex.main = 0.85,
      ...
    )
  }
}

plot_drift <- function(x, data, lineage, top, ...) {
  d <- item_drift(x, data, lineage, top = top)
  at <- as.Date(rownames(d$mix))

  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old))
  graphics::layout(matrix(1:2), heights = c(3, 1.3))
  graphics::par(mar = c(1, 10, 3, 1))
  graphics::image(
    seq_along(at),
    seq_len(ncol(d$mix)),
    d$mix[, rev(seq_len(ncol(d$mix))), drop = FALSE],
    col = grDevices::hcl.colors(30, "YlGnBu", rev = TRUE),
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = paste("Item mix of", lineage_names(x, lineage)),
    ...
  )
  graphics::axis(
    2,
    at = seq_len(ncol(d$mix)),
    labels = rev(colnames(d$mix)),
    las = 1,
    cex.axis = 0.7
  )
  graphics::box()
  graphics::par(mar = c(4, 10, 0.5, 1))
  graphics::plot(
    seq_along(at),
    d$from_first,
    type = "b",
    pch = 16,
    cex = 0.6,
    ylim = c(0, 1),
    xaxt = "n",
    xlab = "Slice starting",
    ylab = "Distance",
    xlim = c(0.5, length(at) + 0.5)
  )
  graphics::lines(
    seq_along(at),
    d$from_last,
    type = "b",
    pch = 1,
    cex = 0.6,
    col = "grey50"
  )
  ticks <- unique(round(seq(1, length(at), length.out = min(6, length(at)))))
  graphics::axis(1, at = ticks, labels = format(at[ticks]))
  graphics::legend(
    "topleft",
    legend = c("from first slice", "from slice before"),
    pch = c(16, 1),
    col = c("black", "grey50"),
    bty = "n",
    cex = 0.7,
    horiz = TRUE
  )
}

plot_diagnostics <- function(x, min_n, ...) {
  d <- slice_diagnostics(x, min_n)
  old <- graphics::par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(old))
  at <- d$from
  shade <- function(top) {
    if (any(d$flux)) {
      graphics::rect(
        at[d$flux],
        0,
        at[d$flux] + x$params$slice_days,
        top,
        col = "grey92",
        border = NA
      )
    }
  }
  panel <- function(y, ylab, main, ylim = c(0, max(1, y, na.rm = TRUE))) {
    graphics::plot(
      at,
      y,
      type = "n",
      ylim = ylim,
      xlab = "",
      ylab = ylab,
      main = main,
      xaxt = "n",
      cex.main = 0.9,
      ...
    )
    shade(ylim[2])
    date_axis(at)
  }

  panel(d$n, "Observations", "Observations per slice")
  graphics::lines(at, d$n, type = "h", lwd = 3, col = "grey40")

  panel(d$lineages, "Lineages", "Lineages per slice")
  graphics::lines(at, d$lineages, lwd = 2)
  graphics::lines(at, d$new, type = "h", lwd = 3, col = "firebrick")
  graphics::legend(
    "topleft",
    c("with observations", "new"),
    col = c("black", "firebrick"),
    lwd = c(2, 3),
    bty = "n",
    cex = 0.7
  )

  panel(d$top_share, "Share", "Biggest and small lineages", ylim = c(0, 1))
  graphics::lines(at, d$top_share, lwd = 2)
  graphics::lines(at, d$small_share, lwd = 2, col = "darkorange")
  graphics::legend(
    "topleft",
    c("biggest lineage", paste("lineages under", min_n)),
    col = c("black", "darkorange"),
    lwd = 2,
    bty = "n",
    cex = 0.7
  )

  if (!is.null(d$ahead)) {
    rng <- range(c(d$ahead, d$within), na.rm = TRUE)
    panel(d$ahead, "Mean log predictive", "Held-out scores", ylim = rng)
    graphics::lines(at, d$ahead, type = "b", pch = 16, cex = 0.6)
    graphics::lines(
      at,
      d$within,
      type = "b",
      pch = 1,
      cex = 0.6,
      col = "grey50"
    )
    graphics::legend(
      "bottomleft",
      c("ahead", "within"),
      pch = c(16, 1),
      col = c("black", "grey50"),
      bty = "n",
      cex = 0.7
    )
  } else {
    graphics::plot.new()
    graphics::title(main = "Held-out scores", cex.main = 0.9)
    graphics::text(
      0.5,
      0.5,
      "Fit with `holdout` to see\nheld-out scores here",
      cex = 0.8,
      col = "grey40"
    )
  }
}

# ---- Helpers ----------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

need <- function(value, what, type) {
  if (is.null(value)) {
    stop("`", what, "` is needed for type = \"", type, "\"", call. = FALSE)
  }
  value
}

biggest_lineage <- function(fit) {
  big <- lineages(fit)
  if (nrow(big) == 0) {
    stop("the fit has no lineages", call. = FALSE)
  }
  big$lineage[1]
}

# The biggest lineage with more than one variant (the biggest lineage if none is
# split).
biggest_split <- function(fit, variants) {
  per_lineage <- tapply(
    variants$variants$variant,
    variants$variants$lineage,
    max
  )
  split <- as.integer(names(per_lineage)[per_lineage > 1])
  big <- lineages(fit)$lineage
  if (length(split) == 0) {
    return(biggest_lineage(fit))
  }
  big[big %in% split][1]
}

# "label (id)" for lineages with a label, "lineage id" otherwise.
lineage_names <- function(fit, ids) {
  summary <- lineages(fit)
  labs <- summary$label[match(ids, summary$lineage)]
  ifelse(is.na(labs), paste("lineage", ids), paste0(labs, " (", ids, ")"))
}

lineage_colours <- function(k, other = FALSE) {
  if (k == 0) {
    return(character())
  }
  n <- if (other) k - 1 else k
  col <- grDevices::hcl.colors(max(2, n), "Dark 3")[seq_len(n)]
  if (other) {
    col <- c(col, "grey80")
  }
  col
}

# The shares of the `top` biggest lineages, named for the legend, with the rest
# as "other" if asked.
top_shares <- function(fit, top, other = FALSE) {
  shares <- lineage_shares(fit)
  keep <- as.character(utils::head(lineages(fit)$lineage, top))
  m <- shares[, keep, drop = FALSE]
  colnames(m) <- lineage_names(fit, as.integer(keep))
  if (other) {
    rest <- 1 - rowSums(m)
    rest[rowSums(shares) == 0] <- 0
    if (any(rest > 1e-9)) m <- cbind(m, other = pmax(0, rest))
  }
  m
}

# The rows of the timeline: runs of consecutive slices with observations, and
# the events.
timeline_table <- function(fit, data, top, min_n) {
  ev <- marks_at_last_seen(lineage_events(fit, data, min_n = min_n), fit)
  obs <- fit$obs
  if (!is.null(obs$lineage_raw)) {
    obs$lineage <- obs$lineage_raw
  }
  obs <- obs[!is.na(obs$lineage), ]
  sizes <- sort(table(obs$lineage), decreasing = TRUE)
  sizes <- sizes[sizes >= min_n]
  ids <- utils::head(as.integer(names(sizes)), top)
  # Order rows by first appearance, so splits sit near their parents.
  first <- tapply(obs$slice, obs$lineage, min)[as.character(ids)]
  ids <- ids[order(first, ids)]

  days <- fit$params$slice_days
  runs <- lapply(ids, function(l) {
    s <- sort(unique(obs$slice[obs$lineage == l]))
    breaks <- c(0, which(diff(s) > 1), length(s))
    data.frame(
      lineage = l,
      start = fit$slices$from[s[breaks[-length(breaks)] + 1]],
      end = fit$slices$from[s[breaks[-1]]] + days
    )
  })
  runs <- if (length(runs) > 0) {
    do.call(rbind, runs)
  } else {
    data.frame(
      lineage = integer(),
      start = as.Date(character()),
      end = as.Date(character())
    )
  }
  list(
    lineages = as.character(ids),
    names = lineage_names(fit, ids),
    runs = runs,
    events = ev[ev$lineage %in% ids & ev$event != "present", ]
  )
}

# The plots mark a death where the lineage's line or band ends, its last slice
# with observations, rather than at the slice it was closed in.
marks_at_last_seen <- function(ev, fit) {
  dead <- ev$event == "death"
  ev$slice[dead] <- ev$last_seen[dead]
  ev$date[dead] <- fit$slices$from[ev$last_seen[dead]]
  ev
}

stacked_area <- function(at, m, col, ylab, ...) {
  graphics::plot(
    range(at),
    c(0, 1),
    type = "n",
    xlab = "Slice starting",
    ylab = ylab,
    xaxt = "n",
    ...
  )
  top <- t(apply(m, 1, cumsum))
  if (ncol(m) == 1) {
    top <- t(top)
  }
  bottom <- cbind(0, top[, -ncol(top), drop = FALSE])
  for (j in seq_len(ncol(m))) {
    graphics::polygon(
      c(at, rev(at)),
      c(top[, j], rev(bottom[, j])),
      col = col[j],
      border = NA
    )
  }
}

date_axis <- function(at) {
  at <- sort(unique(at))
  graphics::axis.Date(
    1,
    at = at[unique(round(seq(1, length(at), length.out = min(6, length(at)))))]
  )
}
