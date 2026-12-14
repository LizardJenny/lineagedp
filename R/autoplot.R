#' Plot a fit with ggplot2
#'
#' The views of [plot.lineage_fit()], drawn with ggplot2 (which must be
#' installed). The result is a ggplot object, so it can be themed, faceted
#' further or saved with [ggplot2::ggsave()].
#'
#' @param object A `lineage_fit`.
#' @inheritParams plot.lineage_fit
#' @param ... For `type = "clusters"`, `slices`: the slices to map.
#'
#' @return A ggplot object.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   sim <- simulate_lineages(
#'     weeks = 12,
#'     obs_per_week = 40,
#'     offshoots = 6,
#'     seed = 1
#'   )
#'   fit <- lineage_fit(
#'     sim$data,
#'     sim$info$date,
#'     sim$info$label,
#'     item_weights = sim$item_weights,
#'     part_weights = sim$part_weights
#'   )
#'   ggplot2::autoplot(fit, style = "stacked")
#'   ggplot2::autoplot(fit, "timeline", data = sim$data)
#'   ggplot2::autoplot(fit, "flow", data = sim$data)
#'   ggplot2::autoplot(fit, "signature", data = sim$data, top = 4)
#'   ggplot2::autoplot(fit, "drift", data = sim$data)
#'   ggplot2::autoplot(fit, "diagnostics")
#'   ggplot2::autoplot(fit, "clusters", data = sim$data)
#' }
#' @exportS3Method ggplot2::autoplot
autoplot.lineage_fit <- function(
  object,
  type = c(
    "shares",
    "timeline",
    "flow",
    "variants",
    "signature",
    "drift",
    "diagnostics",
    "clusters"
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
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "autoplot() needs the ggplot2 package; plot() draws the same views with ",
      "base graphics",
      call. = FALSE
    )
  }
  type <- match.arg(type)
  style <- match.arg(style)
  switch(
    type,
    shares = gg_shares(object, top %||% 8, style, col),
    timeline = gg_timeline(object, data, top %||% 15, col, min_n),
    flow = gg_flow(object, data, top %||% 12, col, min_n),
    variants = gg_variants(
      object,
      need(variants, "variants", type),
      lineage %||% biggest_split(object, variants),
      col
    ),
    signature = gg_signature(
      object,
      need(data, "data", type),
      variants,
      lineage,
      top %||% 4,
      min_n
    ),
    drift = gg_drift(
      object,
      need(data, "data", type),
      lineage %||% biggest_lineage(object),
      top %||% 15
    ),
    diagnostics = gg_diagnostics(object, min_n),
    clusters = gg_clusters(
      object,
      need(data, "data", type),
      variants,
      lineage,
      top %||% 8,
      col,
      ...
    )
  )
}

# Long form of a slice-by-group matrix with dates as row names.
long_shares <- function(m, group = "lineage") {
  data.frame(
    from = rep(as.Date(rownames(m)), ncol(m)),
    group = factor(rep(colnames(m), each = nrow(m)), levels = colnames(m)),
    share = as.vector(m)
  )
}

gg_shares <- function(fit, top, style, col) {
  m <- top_shares(fit, top, other = style == "stacked")
  d <- long_shares(m)
  if (is.null(col)) {
    col <- lineage_colours(ncol(m), other = style == "stacked")
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$from, .data$share))
  p <- if (style == "lines") {
    p +
      ggplot2::geom_line(ggplot2::aes(colour = .data$group), linewidth = 0.8) +
      ggplot2::scale_colour_manual(values = col, name = NULL)
  } else {
    p +
      ggplot2::geom_area(
        ggplot2::aes(fill = .data$group),
        position = ggplot2::position_stack(reverse = TRUE)
      ) +
      ggplot2::scale_fill_manual(values = col, name = NULL)
  }
  flux <- fit$slices$from[fit$slices$flux]
  if (length(flux) > 0) {
    p <- p +
      ggplot2::geom_rug(
        data = data.frame(from = flux),
        ggplot2::aes(x = .data$from),
        inherit.aes = FALSE
      )
  }
  p +
    ggplot2::labs(x = "Slice starting", y = "Share of observations") +
    ggplot2::theme_minimal()
}

gg_timeline <- function(fit, data, top, col, min_n) {
  tl <- timeline_table(fit, data, top, min_n)
  levels <- rev(tl$names)
  name_of <- stats::setNames(tl$names, tl$lineages)
  runs <- tl$runs
  runs$name <- factor(name_of[as.character(runs$lineage)], levels = levels)
  ev <- tl$events
  days <- fit$params$slice_days
  ev$at <- ev$date + ifelse(ev$event == "death", days, 0)
  ev$name <- factor(name_of[as.character(ev$lineage)], levels = levels)
  if (is.null(col)) {
    col <- lineage_colours(length(tl$lineages))
  }
  y <- function(n) as.numeric(factor(n, levels = levels))

  p <- ggplot2::ggplot()
  flux <- fit$slices$from[fit$slices$flux]
  if (length(flux) > 0) {
    p <- p +
      ggplot2::annotate(
        "rect",
        xmin = flux,
        xmax = flux + days,
        ymin = -Inf,
        ymax = Inf,
        fill = "grey92"
      )
  }
  p <- p +
    ggplot2::geom_rect(
      data = runs,
      ggplot2::aes(
        xmin = .data$start,
        xmax = .data$end,
        ymin = y(.data$name) - 0.3,
        ymax = y(.data$name) + 0.3,
        fill = .data$name
      ),
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = stats::setNames(col, tl$names))

  link <- ev[
    ev$event %in%
      c("split", "offshoot", "merge") &
      as.character(ev$other) %in% tl$lineages,
  ]
  if (nrow(link) > 0) {
    down <- link$event != "merge"
    link$from_y <- y(name_of[as.character(ifelse(
      down,
      link$other,
      link$lineage
    ))])
    link$to_y <- y(name_of[as.character(ifelse(
      down,
      link$lineage,
      link$other
    ))])
    p <- p +
      ggplot2::geom_segment(
        data = link,
        ggplot2::aes(
          x = .data$date,
          xend = .data$date,
          y = .data$from_y,
          yend = .data$to_y,
          linetype = .data$event
        ),
        arrow = ggplot2::arrow(length = ggplot2::unit(0.08, "inches")),
        show.legend = FALSE
      ) +
      ggplot2::scale_linetype_manual(
        values = c(split = "solid", offshoot = "dotted", merge = "dashed")
      )
  }
  shapes <- c(
    birth = 16,
    split = 17,
    offshoot = 2,
    `return` = 1,
    merge = 15,
    death = 4
  )
  marks <- ev[ev$event %in% names(shapes), ]
  p +
    ggplot2::geom_point(
      data = marks,
      ggplot2::aes(.data$at, y(.data$name), shape = .data$event)
    ) +
    ggplot2::scale_shape_manual(values = shapes, name = NULL) +
    ggplot2::scale_y_continuous(breaks = seq_along(levels), labels = levels) +
    ggplot2::labs(x = "Slice starting", y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}

gg_variants <- function(fit, variants, lineage, col) {
  m <- variant_shares(fit, variants, lineage)
  live <- which(attr(m, "n") > 0)
  m <- m[min(live):max(live), , drop = FALSE]
  colnames(m) <- paste("variant", colnames(m))
  if (is.null(col)) {
    col <- lineage_colours(ncol(m))
  }
  ggplot2::ggplot(
    long_shares(m),
    ggplot2::aes(.data$from, .data$share, fill = .data$group)
  ) +
    ggplot2::geom_area(position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::scale_fill_manual(values = col, name = NULL) +
    ggplot2::labs(
      x = "Slice starting",
      y = "Share of the lineage's observations",
      title = paste("Variants of", lineage_names(fit, lineage))
    ) +
    ggplot2::theme_minimal()
}

gg_signature <- function(fit, data, variants, lineage, top, min_n, items = 8) {
  if (!is.null(variants)) {
    lineage <- lineage %||% biggest_split(fit, variants)
    sig <- signature_items(
      fit,
      data,
      variants,
      top = items,
      lineages = lineage,
      min_n = min_n
    )
    sig$group <- if (nrow(sig) > 0) {
      paste0(lineage_names(fit, sig$lineage), ", variant ", sig$variant)
    } else {
      character()
    }
  } else {
    keep <- utils::head(lineages(fit, min_n = min_n)$lineage, top)
    sig <- signature_items(
      fit,
      data,
      top = items,
      lineages = keep,
      min_n = min_n
    )
    sig$group <- if (nrow(sig) > 0) {
      lineage_names(fit, sig$lineage)
    } else {
      character()
    }
  }
  if (nrow(sig) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::labs(title = "No signature items") +
        ggplot2::theme_void()
    )
  }
  sig$group <- factor(sig$group, levels = unique(sig$group))
  # Items can repeat across groups, so order them within each facet by a
  # group-specific key.
  sig$key <- factor(
    paste(sig$group, sig$item, sep = "\r"),
    levels = rev(paste(sig$group, sig$item, sep = "\r"))
  )
  ggplot2::ggplot(sig, ggplot2::aes(y = .data$key)) +
    ggplot2::geom_col(ggplot2::aes(x = .data$share), fill = "steelblue") +
    ggplot2::geom_col(ggplot2::aes(x = .data$others), fill = "grey75") +
    ggplot2::facet_wrap(
      ggplot2::vars(.data$group),
      scales = "free_y",
      ncol = 2
    ) +
    ggplot2::scale_y_discrete(labels = function(k) sub(".*\r", "", k)) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Share holding the item (grey: the others)", y = NULL) +
    ggplot2::theme_minimal()
}

gg_drift <- function(fit, data, lineage, top) {
  d <- item_drift(fit, data, lineage, top = top)
  mix <- d$mix
  tiles <- data.frame(
    from = rep(as.Date(rownames(mix)), ncol(mix)),
    item = factor(
      rep(colnames(mix), each = nrow(mix)),
      levels = rev(colnames(mix))
    ),
    share = as.vector(mix)
  )
  ggplot2::ggplot(
    tiles,
    ggplot2::aes(.data$from, .data$item, fill = .data$share)
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_distiller(
      palette = "YlGnBu",
      direction = 1,
      name = "Share of\nitem mix"
    ) +
    ggplot2::labs(
      x = "Slice starting",
      y = NULL,
      title = paste("Item mix of", lineage_names(fit, lineage)),
      subtitle = sprintf(
        "Hellinger distance from first slice at the end: %.2f",
        d$from_first[length(d$from_first)]
      )
    ) +
    ggplot2::theme_minimal()
}

gg_diagnostics <- function(fit, min_n) {
  d <- slice_diagnostics(fit, min_n)
  part <- function(panel, series, y) {
    data.frame(from = d$from, panel = panel, series = series, y = y)
  }
  long <- rbind(
    part("Observations", "observations", d$n),
    part("Lineages", "with observations", d$lineages),
    part("Lineages", "new", d$new),
    part("Share", "biggest lineage", d$top_share),
    part("Share", paste("lineages under", min_n), d$small_share)
  )
  if (!is.null(d$ahead)) {
    long <- rbind(
      long,
      part("Held-out log predictive", "ahead", d$ahead),
      part("Held-out log predictive", "within", d$within)
    )
  }
  long$panel <- factor(long$panel, levels = unique(long$panel))
  p <- ggplot2::ggplot(
    long,
    ggplot2::aes(.data$from, .data$y, colour = .data$series)
  )
  flux <- fit$slices$from[fit$slices$flux]
  if (length(flux) > 0) {
    p <- p +
      ggplot2::annotate(
        "rect",
        xmin = flux,
        xmax = flux + fit$params$slice_days,
        ymin = -Inf,
        ymax = Inf,
        fill = "grey92"
      )
  }
  p +
    ggplot2::geom_line(na.rm = TRUE) +
    ggplot2::geom_point(size = 0.8, na.rm = TRUE) +
    ggplot2::facet_wrap(
      ggplot2::vars(.data$panel),
      scales = "free_y",
      ncol = 2
    ) +
    ggplot2::labs(x = "Slice starting", y = NULL, colour = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
}

gg_clusters <- function(fit, data, variants, lineage, top, col, slices = NULL) {
  m <- cluster_map(fit, data, slices = slices, variants = variants)
  explained <- attr(m, "explained")
  g <- map_groups(fit, m, variants, lineage, top)
  if (is.null(col)) {
    col <- lineage_colours(length(g$levels))
  }
  m$group <- factor(g$group, levels = c(g$levels, "other"))
  m <- m[order(m$group != "other"), ]
  ggplot2::ggplot(m, ggplot2::aes(.data$x, .data$y, colour = .data$group)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.8) +
    ggplot2::scale_colour_manual(
      values = c(stats::setNames(col, g$levels), other = "grey85"),
      name = NULL
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      x = sprintf("Component 1 (%.0f%%)", 100 * explained[1]),
      y = sprintf("Component 2 (%.0f%%)", 100 * explained[2]),
      title = g$title
    ) +
    ggplot2::theme_minimal()
}

utils::globalVariables(".data")
