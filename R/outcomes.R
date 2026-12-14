#' Outcomes by lineage
#'
#' How an outcome of the observations differs between lineages and over time:
#' the win rate of each archetype week by week, the vote choice of each group of
#' survey respondents, the detection rate of each malware family. The outcome is
#' not used to fit the lineages, only summarised over them, so this works on any
#' fit.
#'
#' @section Outcomes:
#' The kind of summary follows the kind of `outcome`:
#' \describe{
#'   \item{A rate}{`TRUE`/`FALSE`, or numbers that are all 0 or 1 (won or lost,
#'     voted or not): the weighted share of 1s, with a Wilson interval.}
#'   \item{A mean}{Any other numbers (a match win share, a turnout score): the
#'     weighted mean, with an interval from its linearised standard error and a
#'     t quantile. When every outcome is between 0 and 1, the interval is kept
#'     between 0 and 1.}
#'   \item{A choice}{Text or a factor (the party a respondent votes for): one
#'     row per category in each cell, holding that category's weighted share,
#'     with a Wilson interval. The shares of a cell sum to 1. A factor keeps its
#'     levels and their order, unused levels included.} }
#'
#' For a win rate over games played, give each observation (each deck) its share
#' of games won as `outcome` and its number of games as `weights`: the estimate
#' is then the lineage's wins over its games.
#'
#' @section Weights:
#' `weights` are per observation, such as survey weights or games played.
#' Estimates are weighted means and shares. Intervals use the effective sample
#' size (Kish), `sum(w)^2 / sum(w^2)`, so uneven weights widen them; with no
#' weights it is the number of observations.
#'
#' Without `weights`, a fit made with `obs_weights` (see [lineage_fit()]) uses
#' its own weights, `fit$obs$weight`. Those are rescaled to average 1 within
#' each slice, so each slice counts as its number of observations: for estimates
#' pooled over slices (`by = "lineage"`) across survey waves with weights on
#' different scales, pass the raw survey weights as `weights` instead. Use
#' `weights = 1` to count every observation once.
#'
#' @param fit A `lineage_fit`.
#' @param outcome The outcome of each observation, laid out like `date` in
#'   [lineage_fit()]: named by observation id or in the order of `fit$obs`.
#'   Logical, numeric, text or a factor; see the Outcomes section. `NA` leaves
#'   an observation out.
#' @param weights Optional non-negative weight of each observation, laid out
#'   like `outcome`, or one number for all. Observations with weight 0 are left
#'   out. By default, the fit's `obs_weights` if it has them, otherwise 1 each.
#' @param by `"slice"` for one estimate per lineage per slice, or `"lineage"`
#'   for one per lineage over the whole fit.
#' @param level Confidence level of the intervals.
#' @param min_n Cells (a lineage in a slice, or a lineage) with fewer
#'   observations are left out.
#'
#' @return A data frame of class `lineage_outcomes`, one row per cell (and per
#'   category, for a choice): `slice` and `from` (with `by = "slice"`),
#'   `lineage`, `label` (the lineage's most common label, as in [lineages()]),
#'   `category` (for a choice), `n` (observations counted), `weight` (their
#'   total weight), `n_eff` (effective sample size), `estimate`, `lower` and
#'   `upper`. Rows run from the biggest lineage to the smallest, then by slice.
#'   The attribute `overall` holds the same summary over all fitted observations
#'   pooled, for comparison. Held-out observations have no lineage and are left
#'   out of both.
#'
#' @seealso [plot.lineage_outcomes()] to draw them, [lineage_shares()] for how
#'   big each lineage is.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 1)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label)
#'
#' # A made-up outcome: one planted lineage wins more often than the rest.
#' set.seed(1)
#' strong <- sim$info$lineage == sim$info$lineage[1]
#' won <- stats::rbinom(nrow(sim$info), 1, ifelse(strong, 0.65, 0.45))
#' head(lineage_outcomes(fit, won))
#' lineage_outcomes(fit, won, by = "lineage")
#' plot(lineage_outcomes(fit, won, min_n = 5))
#'
#' # A choice, with weights.
#' vote <- sample(c("A", "B", "C"), nrow(sim$info), replace = TRUE)
#' w <- stats::runif(nrow(sim$info), 0.5, 2)
#' head(lineage_outcomes(fit, vote, weights = w, by = "lineage"))
#' @export
lineage_outcomes <- function(
  fit,
  outcome,
  weights = NULL,
  by = c("slice", "lineage"),
  level = 0.95,
  min_n = 1
) {
  stopifnot(inherits(fit, "lineage_fit"))
  by <- match.arg(by)
  if (
    !(is.numeric(level) &&
      length(level) == 1 &&
      is.finite(level) &&
      level > 0 &&
      level < 1)
  ) {
    stop("`level` must be a number between 0 and 1", call. = FALSE)
  }
  if (
    !(is.numeric(min_n) && length(min_n) == 1 && is.finite(min_n) && min_n >= 1)
  ) {
    stop("`min_n` must be a number of at least 1", call. = FALSE)
  }

  ids <- fit$obs$obs
  y <- per_obs(outcome, ids, "outcome")
  w <- if (
    !is.null(weights) &&
      length(weights) == 1 &&
      is.null(names(weights)) &&
      length(ids) != 1
  ) {
    rep(weights, length(ids))
  } else if (!is.null(weights)) {
    per_obs(weights, ids, "weights")
  } else if (!is.null(fit$obs[["weight"]])) {
    fit$obs[["weight"]] # the fit's obs_weights, rescaled within each slice
  } else {
    rep(1, length(ids))
  }
  if (!(is.numeric(w) && !anyNA(w) && all(is.finite(w)) && all(w >= 0))) {
    stop(
      "`weights` must be non-negative numbers, one per observation",
      call. = FALSE
    )
  }
  type <- outcome_type(y)
  cats <- NULL
  if (type == "choice") {
    if (!is.factor(y)) {
      y <- factor(y)
    }
    cats <- levels(y)
    y <- as.character(y)
  } else {
    y <- as.numeric(y)
  }
  bounded <- type == "mean" && all(y >= 0 & y <= 1, na.rm = TRUE)

  ok <- !is.na(fit$obs$lineage) & !is.na(y) & w > 0
  if (!any(ok)) {
    stop(
      "no fitted observation has an outcome (and a weight above 0)",
      call. = FALSE
    )
  }

  obs <- fit$obs[ok, , drop = FALSE]
  y <- y[ok]
  w <- w[ok]
  slice <- if (by == "slice") obs$slice else rep(NA_integer_, nrow(obs))

  summarise <- function(lineage) {
    key <- paste(lineage, slice)
    groups <- split(seq_along(y), factor(key, levels = unique(key)))
    rows <- lapply(groups, function(i) {
      if (length(i) < min_n) {
        return(NULL)
      }
      out <- outcome_cell(y[i], w[i], type, cats, level, bounded)
      cbind(
        data.frame(
          slice = slice[i[1]],
          lineage = lineage[i[1]],
          stringsAsFactors = FALSE
        ),
        out
      )
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows) == 0) {
      return(cbind(
        data.frame(slice = integer(), lineage = integer()),
        outcome_cell(numeric(), numeric(), type, cats, level, bounded)
      ))
    }
    do.call(rbind, rows)
  }

  out <- summarise(obs$lineage)
  overall <- summarise(rep(NA_integer_, nrow(obs)))

  # Biggest lineage first (as in lineages()), then by slice, then categories in
  # their order.
  info <- lineages(fit)
  rank <- match(out$lineage, info$lineage)
  cat_rank <- function(d) {
    if (is.null(cats)) rep(0L, nrow(d)) else match(d$category, cats)
  }
  out <- out[order(rank, out$slice, cat_rank(out)), , drop = FALSE]
  out$label <- info$label[match(out$lineage, info$lineage)]
  overall <- overall[order(overall$slice, cat_rank(overall)), , drop = FALSE]

  stat_cols <- c(
    if (!is.null(cats)) "category",
    "n",
    "weight",
    "n_eff",
    "estimate",
    "lower",
    "upper"
  )
  if (by == "slice") {
    out$from <- fit$slices$from[out$slice]
    overall$from <- fit$slices$from[overall$slice]
    out <- out[, c("slice", "from", "lineage", "label", stat_cols)]
    overall <- overall[, c("slice", "from", stat_cols)]
  } else {
    out <- out[, c("lineage", "label", stat_cols)]
    overall <- overall[, stat_cols]
  }
  rownames(out) <- NULL
  rownames(overall) <- NULL

  structure(
    out,
    class = c("lineage_outcomes", "data.frame"),
    overall = overall,
    type = type,
    by = by,
    level = level,
    slices = fit$slices$from
  )
}

# "rate" (0/1 or TRUE/FALSE), "mean" (other numbers) or "choice" (text or a
# factor).
outcome_type <- function(y) {
  if (is.logical(y)) {
    return("rate")
  }
  if (is.factor(y) || is.character(y)) {
    return("choice")
  }
  if (is.numeric(y)) {
    seen <- y[!is.na(y)]
    if (any(!is.finite(seen))) {
      stop("`outcome` must be finite where it is not NA", call. = FALSE)
    }
    if (all(seen %in% c(0, 1))) {
      return("rate")
    }
    return("mean")
  }
  stop("`outcome` must be logical, numeric, text or a factor", call. = FALSE)
}

# The summary of one cell: one row, or one row per category for a choice.
outcome_cell <- function(y, w, type, cats, level, bounded) {
  n <- length(y)
  sw <- sum(w)
  n_eff <- if (n > 0) sw^2 / sum(w^2) else numeric()
  if (type == "choice") {
    p <- if (n > 0) {
      vapply(cats, function(k) sum(w[y == k]) / sw, numeric(1))
    } else {
      numeric()
    }
    ci <- wilson(p, n_eff, level)
    return(data.frame(
      category = if (n > 0) cats else character(),
      n = rep(n, length(p)),
      weight = rep(sw, length(p)),
      n_eff = rep(n_eff, length(p)),
      estimate = unname(p),
      lower = ci$lower,
      upper = ci$upper,
      stringsAsFactors = FALSE
    ))
  }
  if (n == 0) {
    return(data.frame(
      n = integer(),
      weight = numeric(),
      n_eff = numeric(),
      estimate = numeric(),
      lower = numeric(),
      upper = numeric()
    ))
  }
  est <- sum(w * y) / sw
  if (type == "rate") {
    ci <- wilson(est, n_eff, level)
  } else if (n > 1) {
    # Linearised standard error of a weighted mean; sd / sqrt(n) when the
    # weights are equal.
    se <- sqrt(sum(w^2 * (y - est)^2) * n / (n - 1)) / sw
    q <- stats::qt(1 - (1 - level) / 2, df = max(1, n_eff - 1))
    ci <- list(lower = est - q * se, upper = est + q * se)
    if (bounded) ci <- list(lower = max(0, ci$lower), upper = min(1, ci$upper))
  } else {
    ci <- list(lower = NA_real_, upper = NA_real_)
  }
  data.frame(
    n = n,
    weight = sw,
    n_eff = n_eff,
    estimate = est,
    lower = ci$lower,
    upper = ci$upper
  )
}

# Wilson score interval for a share p from an (effective) sample of n.
wilson <- function(p, n, level) {
  if (length(p) == 0) {
    return(list(lower = numeric(), upper = numeric()))
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  list(
    lower = unname(pmax(0, centre - half)),
    upper = unname(pmin(1, centre + half))
  )
}

#' Plot outcomes by lineage
#'
#' Draws a [lineage_outcomes()] table. With `by = "slice"`, one line per lineage
#' over time (the `top` biggest), with its intervals as bars and the pooled
#' outcome of all observations as a dashed line. With `by = "lineage"`, one
#' point per lineage with its interval, the pooled outcome as a dashed line. For
#' a choice, one panel per category. `autoplot()` draws the same with ggplot2.
#'
#' @param x,object A `lineage_outcomes`.
#' @param top Lineages to draw, the biggest by total weight.
#' @param lineages Lineage ids to draw, in place of the `top` biggest.
#' @param categories For a choice, the categories to draw (one panel each); by
#'   default all.
#' @param intervals Draw the intervals?
#' @param overall Draw the pooled outcome of all observations?
#' @param col Optional colours, one per lineage drawn.
#' @param ylab Label of the outcome axis.
#' @param ... Passed to the main plotting call (base graphics only).
#'
#' @return `plot()`: `x`, invisibly. `autoplot()`: a ggplot object.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 1)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label)
#' set.seed(1)
#' won <- stats::rbinom(nrow(sim$info), 1, 0.5)
#' plot(lineage_outcomes(fit, won, min_n = 5), top = 4)
#' plot(lineage_outcomes(fit, won, by = "lineage"))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::autoplot(lineage_outcomes(fit, won, min_n = 5), top = 4)
#' }
#' @export
plot.lineage_outcomes <- function(
  x,
  top = 6,
  lineages = NULL,
  categories = NULL,
  intervals = TRUE,
  overall = TRUE,
  col = NULL,
  ylab = NULL,
  ...
) {
  d <- outcomes_to_draw(x, top, lineages, categories)
  if (is.null(col)) {
    col <- lineage_colours(length(d$ids))
  }
  if (is.null(ylab)) {
    ylab <- d$ylab
  }
  panels <- d$categories %||% NA_character_

  if (length(panels) > 1) {
    old <- graphics::par(mfrow = grDevices::n2mfrow(length(panels)))
    on.exit(graphics::par(old))
  }
  for (k in panels) {
    rows <- if (is.na(k)) {
      d$rows
    } else {
      d$rows[d$rows$category == k, , drop = FALSE]
    }
    pooled <- if (is.null(d$overall) || is.na(k)) {
      d$overall
    } else {
      d$overall[d$overall$category == k, , drop = FALSE]
    }
    main <- if (is.na(k)) "" else k
    lab <- if (is.na(k)) ylab else paste(ylab, k)
    if (d$by == "slice") {
      draw_outcome_lines(
        rows,
        pooled,
        d,
        col,
        intervals,
        overall,
        lab,
        main,
        ...
      )
    } else {
      draw_outcome_points(
        rows,
        pooled,
        d,
        col,
        intervals,
        overall,
        lab,
        main,
        ...
      )
    }
  }
  invisible(x)
}

#' @rdname plot.lineage_outcomes
#' @exportS3Method ggplot2::autoplot
autoplot.lineage_outcomes <- function(
  object,
  top = 6,
  lineages = NULL,
  categories = NULL,
  intervals = TRUE,
  overall = TRUE,
  col = NULL,
  ylab = NULL,
  ...
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "autoplot() needs the ggplot2 package; plot() draws the same with base ",
      "graphics",
      call. = FALSE
    )
  }
  d <- outcomes_to_draw(object, top, lineages, categories)
  if (is.null(col)) {
    col <- lineage_colours(length(d$ids))
  }
  if (is.null(ylab)) {
    ylab <- d$ylab
  }
  rows <- d$rows
  rows$group <- factor(d$names[match(rows$lineage, d$ids)], levels = d$names)

  if (d$by == "slice") {
    # Lines join consecutive slices only, as in plot(): a lineage missing from a
    # slice breaks its line.
    cell <- paste(
      rows$lineage,
      if (is.null(rows$category)) "" else rows$category
    )
    o <- order(cell, rows$slice)
    rows <- rows[o, , drop = FALSE]
    cell <- cell[o]
    gap <- c(TRUE, cell[-1] != cell[-length(cell)] | diff(rows$slice) != 1)
    rows$run <- cumsum(gap)
    p <- ggplot2::ggplot(
      rows,
      ggplot2::aes(.data$from, .data$estimate, colour = .data$group)
    )
    if (overall && !is.null(d$overall) && nrow(d$overall) > 0) {
      p <- p +
        ggplot2::geom_line(
          data = d$overall,
          ggplot2::aes(.data$from, .data$estimate),
          inherit.aes = FALSE,
          linetype = "dashed",
          colour = "grey30"
        )
    }
    if (intervals) {
      p <- p +
        ggplot2::geom_linerange(
          ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
          alpha = 0.4,
          na.rm = TRUE
        )
    }
    p <- p +
      ggplot2::geom_line(ggplot2::aes(group = .data$run), na.rm = TRUE) +
      ggplot2::geom_point(size = 1.2, na.rm = TRUE) +
      ggplot2::labs(x = "Slice starting", y = ylab, colour = NULL)
  } else {
    p <- ggplot2::ggplot(
      rows,
      ggplot2::aes(.data$estimate, .data$group, colour = .data$group)
    )
    if (overall && !is.null(d$overall) && nrow(d$overall) > 0) {
      p <- p +
        ggplot2::geom_vline(
          data = d$overall,
          ggplot2::aes(xintercept = .data$estimate),
          linetype = "dashed",
          colour = "grey30"
        )
    }
    if (intervals) {
      p <- p +
        ggplot2::geom_linerange(
          ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
          linewidth = 0.8,
          na.rm = TRUE
        )
    }
    p <- p +
      ggplot2::geom_point(size = 2) +
      ggplot2::scale_y_discrete(limits = rev(d$names)) +
      ggplot2::guides(colour = "none") +
      ggplot2::labs(x = ylab, y = NULL)
  }
  if (!is.null(d$categories)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$category))
  }
  p +
    ggplot2::scale_colour_manual(values = stats::setNames(col, d$names)) +
    ggplot2::theme_minimal()
}

# The rows, lineages, names and settings a plot of outcomes needs.
outcomes_to_draw <- function(x, top, lineages, categories) {
  stopifnot(inherits(x, "lineage_outcomes"))
  if (nrow(x) == 0) {
    stop("there are no outcomes to draw", call. = FALSE)
  }
  by <- attr(x, "by") %||% if ("from" %in% names(x)) "slice" else "lineage"
  type <- attr(x, "type") %||%
    if ("category" %in% names(x)) "choice" else "rate"
  pooled <- attr(x, "overall")

  if (is.null(lineages)) {
    # Total weight of each lineage: count each cell once, not once per category.
    cell <- if (by == "slice") {
      paste(x$lineage, x$slice)
    } else {
      as.character(x$lineage)
    }
    once <- !duplicated(cell)
    size <- tapply(x$weight[once], x$lineage[once], sum)
    ids <- utils::head(as.integer(names(sort(-size))), top)
  } else {
    ids <- lineages[lineages %in% x$lineage]
    if (length(ids) == 0) stop("none of `lineages` has outcomes", call. = FALSE)
  }
  rows <- x[x$lineage %in% ids, , drop = FALSE]

  cats <- NULL
  if ("category" %in% names(x)) {
    cats <- categories %||% unique(x$category)
    if (!all(cats %in% x$category)) {
      stop("`categories` names categories not in the outcomes", call. = FALSE)
    }
    rows <- rows[rows$category %in% cats, , drop = FALSE]
    if (!is.null(pooled)) {
      pooled <- pooled[pooled$category %in% cats, , drop = FALSE]
    }
  }

  labs <- x$label[match(ids, x$lineage)]
  shown <- ifelse(
    is.na(labs),
    paste("lineage", ids),
    paste0(labs, " (", ids, ")")
  )
  ylab <- switch(type, rate = "Rate", mean = "Mean outcome", choice = "Share")
  list(
    rows = as.data.frame(rows),
    overall = pooled,
    ids = ids,
    names = shown,
    categories = cats,
    by = by,
    ylab = ylab,
    slices = attr(x, "slices")
  )
}

draw_outcome_lines <- function(
  rows,
  pooled,
  d,
  col,
  intervals,
  overall,
  ylab,
  main,
  ...
) {
  at <- rows$from
  if (!is.null(d$slices)) {
    at <- c(at, d$slices)
  }
  if (!is.null(pooled)) {
    at <- c(at, pooled$from)
  }
  at <- sort(unique(at))
  m <- matrix(NA_real_, length(at), length(d$ids))
  slot <- cbind(match(rows$from, at), match(rows$lineage, d$ids))
  m[slot] <- rows$estimate

  ylim <- range(
    c(
      rows$estimate,
      if (intervals) c(rows$lower, rows$upper),
      if (overall && !is.null(pooled)) pooled$estimate
    ),
    na.rm = TRUE
  )
  if (!all(is.finite(ylim))) {
    ylim <- c(0, 1)
  }
  graphics::matplot(
    at,
    m,
    type = "o",
    lty = 1,
    lwd = 2,
    pch = 16,
    cex = 0.8,
    col = col,
    ylim = ylim,
    xlab = "Slice starting",
    ylab = ylab,
    main = main,
    xaxt = "n",
    ...
  )
  date_axis(at)
  if (intervals) {
    shown <- !is.na(rows$lower) & !is.na(rows$upper)
    if (any(shown)) {
      graphics::segments(
        rows$from[shown],
        rows$lower[shown],
        rows$from[shown],
        rows$upper[shown],
        col = grDevices::adjustcolor(
          col[match(rows$lineage[shown], d$ids)],
          0.4
        ),
        lwd = 3
      )
    }
  }
  if (overall && !is.null(pooled) && nrow(pooled) > 0) {
    graphics::lines(pooled$from, pooled$estimate, lty = 2, col = "grey30")
  }
  graphics::legend(
    "topright",
    legend = c(d$names, if (overall && !is.null(pooled)) "all"),
    col = c(col, if (overall && !is.null(pooled)) "grey30"),
    lty = c(rep(1, length(d$ids)), if (overall && !is.null(pooled)) 2),
    lwd = c(rep(2, length(d$ids)), if (overall && !is.null(pooled)) 1),
    bty = "n",
    cex = 0.75
  )
}

draw_outcome_points <- function(
  rows,
  pooled,
  d,
  col,
  intervals,
  overall,
  ylab,
  main,
  ...
) {
  k <- length(d$ids)
  y <- rev(seq_len(k))[match(rows$lineage, d$ids)]
  xlim <- range(
    c(
      rows$estimate,
      if (intervals) c(rows$lower, rows$upper),
      if (overall && !is.null(pooled)) pooled$estimate
    ),
    na.rm = TRUE
  )
  if (!all(is.finite(xlim))) {
    xlim <- c(0, 1)
  }
  old <- graphics::par(mar = c(5, 10, 3, 1))
  on.exit(graphics::par(old))
  graphics::plot(
    rows$estimate,
    y,
    xlim = xlim,
    ylim = c(0.5, k + 0.5),
    yaxt = "n",
    pch = 16,
    cex = 1.2,
    col = col[match(rows$lineage, d$ids)],
    xlab = ylab,
    ylab = "",
    main = main,
    ...
  )
  graphics::axis(
    2,
    at = rev(seq_len(k)),
    labels = d$names,
    las = 1,
    cex.axis = 0.7
  )
  if (intervals) {
    shown <- !is.na(rows$lower) & !is.na(rows$upper)
    if (any(shown)) {
      graphics::segments(
        rows$lower[shown],
        y[shown],
        rows$upper[shown],
        y[shown],
        col = col[match(rows$lineage[shown], d$ids)],
        lwd = 2
      )
    }
  }
  if (overall && !is.null(pooled) && nrow(pooled) > 0) {
    graphics::abline(v = pooled$estimate, lty = 2, col = "grey30")
  }
}
