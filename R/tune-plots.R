# More views of a tuning run (plot.lineage_tune() types "pairs", "count",
# "heatmap" and "seeds"), the refits of its current and recommended settings,
# and side-by-side views of two fits.

#' Refit the current and recommended settings of a tuning run
#'
#' Fits [lineage_fit()] at the current settings (configuration 0) and at the
#' recommended ones of a [lineage_tune()] run, on all the data, so the two can
#' be compared with [plot_compare()]. Tempering (`evidence`) and tuned item or
#' part weights are applied as in the run.
#'
#' @param tuned A `lineage_tune` with `model = "fit"`.
#' @param data,date,label The data, dates and labels the run was given.
#' @param seed Seed of both fits.
#'
#' @return A named list of two `lineage_fit`s, `current` and `recommended` (the
#'   same fit twice when the current settings are the recommendation).
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' tuned <- lineage_tune(sim$data, sim$info$date, sim$info$label, n = 4)
#' fits <- tune_refit(tuned, sim$data, sim$info$date, sim$info$label)
#' plot_compare(fits)
#' @export
tune_refit <- function(tuned, data, date, label = NULL, seed = 1) {
  stopifnot(inherits(tuned, "lineage_tune"))
  if (tuned$model != "fit") {
    stop("tune_refit() refits lineage_fit() runs only", call. = FALSE)
  }
  ids <- unique(as.character(data$obs))
  one <- function(row) {
    config <- as.list(tuned$results[row, names(tuned$space), drop = FALSE])
    args <- fit_args(config, tuned$fixed, data)
    args$date <- stats::setNames(per_obs(date, ids, "date"), ids)
    if (!is.null(label)) {
      args$label <- stats::setNames(per_obs(label, ids, "label"), ids)
    }
    args$seed <- seed
    do.call(lineage_fit, args)
  }
  current <- one(1)
  recommended <- if (tuned$best == 1) current else one(tuned$best)
  list(current = current, recommended = recommended)
}

#' Two fits side by side
#'
#' Draws the same view of two fits next to each other (for example the current
#' and recommended settings from [tune_refit()], or two seeds), or how the
#' lineages of one fit map onto the other's.
#'
#' @param fits A list of two `lineage_fit`s, named for the titles.
#' @param type `"shares"`, `"timeline"` or `"clusters"`: that view of
#'   [plot.lineage_fit()] for each fit. `"crosstab"`: a heat map of the first
#'   fit's lineages (rows) against the second's (columns), each cell the share
#'   of the column's observations in the row, so a column with two strong cells
#'   is a lineage the first fit cuts in two, and a row with two is one it joins.
#' @param data The data, for `"clusters"` (and optional for `"timeline"`).
#' @param top Lineages per fit to show.
#' @param ... Passed on to [plot.lineage_fit()].
#'
#' @return `fits`, invisibly.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' fits <- list(
#'   carry_100 = lineage_fit(
#'     sim$data,
#'     sim$info$date,
#'     sim$info$label,
#'     carry = 100
#'   ),
#'   carry_2000 = lineage_fit(
#'     sim$data,
#'     sim$info$date,
#'     sim$info$label,
#'     carry = 2000
#'   )
#' )
#' plot_compare(fits)
#' plot_compare(fits, "crosstab")
#' @export
plot_compare <- function(
  fits,
  type = c("shares", "timeline", "clusters", "crosstab"),
  data = NULL,
  top = NULL,
  ...
) {
  type <- match.arg(type)
  stopifnot(
    is.list(fits),
    length(fits) == 2,
    all(vapply(fits, inherits, logical(1), "lineage_fit"))
  )
  titles <- if (is.null(names(fits))) c("first", "second") else names(fits)

  if (type == "crosstab") {
    a <- fits[[1]]$obs
    b <- fits[[2]]$obs
    both <- intersect(a$obs[!is.na(a$lineage)], b$obs[!is.na(b$lineage)])
    rows <- lineage_names(fits[[1]], a$lineage[match(both, a$obs)])
    cols <- lineage_names(fits[[2]], b$lineage[match(both, b$obs)])
    plot_crosstab(
      rows,
      cols,
      top_rows = top %||% 12,
      top_cols = top %||% 12,
      ylab = titles[1],
      xlab = titles[2],
      main = paste("Lineages of", titles[1], "against", titles[2])
    )
    return(invisible(fits))
  }

  old <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(old))
  for (k in 1:2) {
    plot.lineage_fit(
      fits[[k]],
      type = type,
      data = data,
      top = top,
      main = titles[k],
      ...
    )
  }
  invisible(fits)
}

#' Fitted lineages against labels
#'
#' A heat map of the lineages of a fit (rows) against the labels of its
#' observations (columns), such as community deck names. Each cell is the share
#' of the label's observations in that lineage, with the count written in: a
#' column with two strong cells is a label the fit cuts in two, and a row with
#' several is a lineage that takes in several labels. Also `plot(fit,
#' "labels")`.
#'
#' @param fit A `lineage_fit`.
#' @param labels Labels of the observations, laid out like `date` in
#'   [lineage_fit()]: named by observation id or in the order of `fit$obs`. By
#'   default the labels the fit was given. Pass other labels (hand labels, say)
#'   to check the fit against labels it didn't see.
#' @param top_lineages,top_labels Lineages and labels to show, the biggest; the
#'   rest are pooled as "other".
#' @param ... Passed to [graphics::image()].
#'
#' @return `label_table()`: a matrix of counts, lineages by labels (unlabelled
#'   observations left out). `plot_labels()`: `fit`, invisibly.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label)
#' label_table(fit)
#' plot_labels(fit)
#' plot_labels(fit, labels = sim$info$lineage)  # against the truth
#' @export
label_table <- function(fit, labels = NULL) {
  stopifnot(inherits(fit, "lineage_fit"))
  labs <- fit_labels(fit, labels)
  ok <- !is.na(fit$obs$lineage) & !is.na(labs) & labs != ""
  unclass(table(lineage = fit$obs$lineage[ok], label = labs[ok]))
}

#' @rdname label_table
#' @export
plot_labels <- function(
  fit,
  labels = NULL,
  top_lineages = 12,
  top_labels = 15,
  ...
) {
  stopifnot(inherits(fit, "lineage_fit"))
  labs <- fit_labels(fit, labels)
  ok <- !is.na(fit$obs$lineage) & !is.na(labs) & labs != ""
  if (!any(ok)) {
    stop("no observation has a label", call. = FALSE)
  }
  plot_crosstab(
    paste("lineage", fit$obs$lineage[ok]),
    labs[ok],
    top_rows = top_lineages,
    top_cols = top_labels,
    ylab = "Lineage",
    xlab = "Label",
    main = "Share of each label's observations in each lineage",
    ...
  )
  invisible(fit)
}

fit_labels <- function(fit, labels) {
  if (is.null(labels)) {
    return(fit$obs$label)
  }
  as.character(per_obs(labels, fit$obs$obs, "labels"))
}

# Heat map of a cross-table, column shares, counts written in. Rows and columns
# beyond the top are pooled as "other"; columns are ordered by the row that
# holds most of them, so matches run down the diagonal.
plot_crosstab <- function(
  rows,
  cols,
  top_rows,
  top_cols,
  xlab,
  ylab,
  main,
  ...
) {
  pool <- function(v, top) {
    keep <- utils::head(names(sort(table(v), decreasing = TRUE)), top)
    ifelse(v %in% keep, v, "other")
  }
  r <- pool(rows, top_rows)
  c2 <- pool(cols, top_cols)
  tab <- unclass(table(r, c2))
  row_order <- order(rownames(tab) == "other", -rowSums(tab))
  tab <- tab[row_order, , drop = FALSE]
  home <- apply(tab, 2, which.max)
  col_order <- order(colnames(tab) == "other", home, -colSums(tab))
  tab <- tab[, col_order, drop = FALSE]
  share <- sweep(tab, 2, pmax(1, colSums(tab)), "/")

  nr <- nrow(tab)
  nc <- ncol(tab)
  old <- graphics::par(mar = c(9, 10, 3, 1))
  on.exit(graphics::par(old))
  graphics::image(
    seq_len(nc),
    seq_len(nr),
    t(share[rev(seq_len(nr)), , drop = FALSE]),
    zlim = c(0, 1),
    col = grDevices::hcl.colors(20, "Blues 3", rev = TRUE),
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = main,
    cex.main = 0.9,
    ...
  )
  graphics::axis(
    1,
    at = seq_len(nc),
    labels = colnames(tab),
    las = 2,
    cex.axis = 0.7
  )
  graphics::axis(
    2,
    at = seq_len(nr),
    labels = rev(rownames(tab)),
    las = 1,
    cex.axis = 0.7
  )
  graphics::mtext(xlab, side = 1, line = 7.5, cex = 0.8)
  graphics::mtext(ylab, side = 2, line = 8.5, cex = 0.8)
  cells <- which(tab[rev(seq_len(nr)), , drop = FALSE] > 0, arr.ind = TRUE)
  flipped <- tab[rev(seq_len(nr)), , drop = FALSE]
  shown <- share[rev(seq_len(nr)), , drop = FALSE]
  graphics::text(
    cells[, 2],
    cells[, 1],
    flipped[cells],
    cex = 0.6,
    col = ifelse(shown[cells] > 0.6, "white", "black")
  )
  graphics::box()
}

# ---- Views of a tuning run
# ------------------------------------------------------------------------------

tune_marks <- function(x, r) {
  best <- r$config == x$results$config[x$best]
  current <- r$config == 0
  list(
    col = ifelse(best, "#C0392B", ifelse(r$pareto, "grey20", "grey60")),
    pch = ifelse(current, 1, 16),
    cex = ifelse(best | current, 1.6, 1)
  )
}

tune_legend <- function(where = "bottomleft") {
  graphics::legend(
    where,
    c("recommended", "current settings", "Pareto front", "other"),
    col = c("#C0392B", "grey20", "grey20", "grey60"),
    pch = c(16, 1, 16, 16),
    bty = "n",
    cex = 0.75
  )
}

tune_ok <- function(x) x$results[is.na(x$results$error), , drop = FALSE]

# Every pair of criteria, and the count of lineages, in one grid.
tune_plot_pairs <- function(x, ...) {
  r <- tune_ok(x)
  crit <- names(x$criteria)
  if (length(crit) < 2) {
    stop("`type = \"pairs\"` needs two or more criteria", call. = FALSE)
  }
  m <- tune_marks(x, r)
  graphics::pairs(
    r[, c(crit, count_name(x$model)), drop = FALSE],
    col = m$col,
    pch = m$pch,
    cex = m$cex,
    gap = 0.4,
    ...
  )
}

# Each criterion against the number of lineages (or variants) the configuration
# finds.
tune_plot_count <- function(x, ...) {
  r <- tune_ok(x)
  crit <- names(x$criteria)
  count <- r[[count_name(x$model)]]
  m <- tune_marks(x, r)
  old <- graphics::par(mfrow = c(1, length(crit)), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(old))
  for (k in seq_along(crit)) {
    graphics::plot(
      count,
      r[[crit[k]]],
      col = m$col,
      pch = m$pch,
      cex = m$cex,
      xlab = paste(
        switch(x$model, variants = "Variants", tree = "Nodes", "Lineages"),
        "of 5 or more"
      ),
      ylab = crit[k],
      main = crit[k],
      cex.main = 0.9,
      ...
    )
    if (k == 1) tune_legend()
  }
}

# A criterion over two settings: the mean over the configurations in each cell.
# Grid values are their own cells; a range from a random search is cut into
# `bins` (on the log scale for a log range). Cells no configuration fell in are
# left blank: nothing is smoothed in.
tune_plot_heatmap <- function(
  x,
  settings = NULL,
  criterion = 1,
  bins = 5,
  ...
) {
  r <- tune_ok(x)
  crit <- names(x$criteria)
  if (is.numeric(criterion)) {
    criterion <- crit[criterion]
  }
  if (!(criterion %in% crit)) {
    stop(
      "`criterion` must be one of ",
      paste(crit, collapse = ", "),
      call. = FALSE
    )
  }
  if (is.null(settings)) {
    settings <- utils::head(names(x$space), 2)
  }
  if (length(settings) != 2 || !all(settings %in% names(x$space))) {
    stop("`settings` must name two tuned settings", call. = FALSE)
  }
  cut_setting <- function(s) {
    v <- r[[s]]
    values <- sort(unique(v))
    if (!is.numeric(v) || length(values) <= bins) {
      f <- factor(v, levels = values)
      return(list(f = f, labels = format(values)))
    }
    range_ <- x$space[[s]]
    lg <- inherits(range_, "tune_range") && range_$log
    t <- if (lg) log(v) else v
    breaks <- seq(min(t), max(t), length.out = bins + 1)
    f <- cut(t, breaks, include.lowest = TRUE, labels = FALSE)
    mids <- (breaks[-1] + breaks[-length(breaks)]) / 2
    list(
      f = factor(f, levels = seq_len(bins)),
      labels = signif(if (lg) exp(mids) else mids, 2)
    )
  }
  a <- cut_setting(settings[1])
  b <- cut_setting(settings[2])
  mean_cell <- tapply(r[[criterion]], list(a$f, b$f), mean, na.rm = TRUE)
  n_cell <- table(a$f, b$f)

  old <- graphics::par(mar = c(4, 4, 3, 6))
  on.exit(graphics::par(old))
  na <- nlevels(a$f)
  nb <- nlevels(b$f)
  zl <- range(mean_cell, na.rm = TRUE)
  pal <- grDevices::hcl.colors(20, "Viridis")
  graphics::image(
    seq_len(na),
    seq_len(nb),
    mean_cell,
    col = pal,
    zlim = zl,
    axes = FALSE,
    xlab = settings[1],
    ylab = settings[2],
    main = paste("Mean", criterion, "by", settings[1], "and", settings[2]),
    cex.main = 0.9,
    ...
  )
  graphics::axis(1, at = seq_len(na), labels = a$labels, cex.axis = 0.8)
  graphics::axis(
    2,
    at = seq_len(nb),
    labels = b$labels,
    cex.axis = 0.8,
    las = 1
  )
  cells <- which(n_cell > 0, arr.ind = TRUE)
  graphics::text(
    cells[, 1],
    cells[, 2],
    paste0(signif(mean_cell[cells], 3), "\n(", n_cell[cells], ")"),
    cex = 0.6,
    col = "white"
  )
  best <- which(r$config == x$results$config[x$best])
  current <- which(r$config == 0)
  graphics::points(
    as.integer(a$f[best]) + 0.3,
    as.integer(b$f[best]) + 0.3,
    pch = 16,
    col = "#C0392B",
    cex = 1.4
  )
  graphics::points(
    as.integer(a$f[current]) - 0.3,
    as.integer(b$f[current]) + 0.3,
    pch = 1,
    cex = 1.4,
    lwd = 2
  )
  graphics::box()
  # A colour key on the right.
  usr <- graphics::par("usr")
  key_x <- usr[2] + c(0.03, 0.08) * diff(usr[1:2])
  key_y <- seq(usr[3], usr[4], length.out = length(pal) + 1)
  graphics::rect(
    key_x[1],
    key_y[-length(key_y)],
    key_x[2],
    key_y[-1],
    col = pal,
    border = NA,
    xpd = NA
  )
  graphics::text(
    key_x[2],
    usr[3:4],
    signif(zl, 3),
    pos = 4,
    cex = 0.7,
    xpd = NA
  )
}

# The criteria seed by seed, for the current settings and the `top`
# configurations by score: whether the best is clearly best or within the noise
# between seeds.
tune_plot_seeds <- function(x, top = 8, ...) {
  if (is.null(x$by_seed)) {
    stop(
      "this tuning run has no per-seed scores; rerun lineage_tune()",
      call. = FALSE
    )
  }
  r <- tune_ok(x)
  crit <- names(x$criteria)
  ordered <- r$config[order(-r$score, r$config)]
  shown <- unique(c(x$results$config[x$best], utils::head(ordered, top), 0))
  shown <- shown[order(match(shown, ordered))]
  shown <- c(setdiff(shown, 0), 0)
  best <- x$results$config[x$best]

  old <- graphics::par(mfrow = c(1, length(crit)), mar = c(5, 4, 2, 1))
  on.exit(graphics::par(old))
  for (k in crit) {
    s <- x$by_seed[x$by_seed$criterion == k & x$by_seed$config %in% shown, ]
    at <- match(s$config, shown)
    col <- ifelse(
      s$config == best,
      "#C0392B",
      ifelse(s$config == 0, "grey20", "grey50")
    )
    graphics::plot(
      at,
      s$value,
      xlim = c(0.5, length(shown) + 0.5),
      pch = 16,
      cex = 0.8,
      col = col,
      xaxt = "n",
      xlab = "",
      ylab = k,
      main = k,
      cex.main = 0.9,
      ...
    )
    means <- tapply(
      s$value,
      factor(s$config, levels = shown),
      mean,
      na.rm = TRUE
    )
    graphics::segments(
      seq_along(shown) - 0.3,
      means,
      seq_along(shown) + 0.3,
      means,
      lwd = 2,
      col = ifelse(shown == best, "#C0392B", "grey20")
    )
    lims <- tapply(
      s$value,
      factor(s$config, levels = shown),
      range,
      na.rm = TRUE
    )
    for (j in seq_along(shown)) {
      if (all(is.finite(lims[[j]]))) {
        graphics::segments(j, lims[[j]][1], j, lims[[j]][2], col = "grey70")
      }
    }
    graphics::axis(
      1,
      at = seq_along(shown),
      las = 2,
      cex.axis = 0.75,
      labels = ifelse(
        shown == 0,
        "current",
        ifelse(shown == best, paste(shown, "(rec.)"), shown)
      )
    )
  }
  graphics::mtext(
    "Configuration (best score first)",
    side = 1,
    line = -1,
    outer = TRUE,
    cex = 0.7
  )
}
