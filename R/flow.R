# The flow view of a fit: plot(fit, "flow") and autoplot(fit, "flow").
#
# Each lineage is a band whose width is its observations in each slice (their
# summed weights, for a fit with obs_weights), the bands stacked slice by slice.
# Bands are stacked by descent: a lineage that split or branched off (an
# offshoot) from another sits right above its parent, so it grows out of the
# parent's edge, and a band narrows to nothing where its lineage dies. Lineages
# beyond the `top` biggest are pooled as "other" at the bottom. Merges are drawn
# as dashed arrows from the merged lineage's last slice to the lineage it
# joined.

# The table behind the flow view: the groups (bands) from the bottom up, each
# band's extent per slice, the event marks, the merge links, and where to label
# each band.
flow_table <- function(fit, data, top, min_n) {
  obs <- fit$obs
  if (!is.null(obs$lineage_raw)) {
    obs$lineage <- obs$lineage_raw
  }
  obs <- obs[!is.na(obs$lineage), ]
  n_slices <- nrow(fit$slices)
  days <- fit$params$slice_days
  mid <- fit$slices$from + days / 2

  wt <- obs[["weight"]] # NULL unless the fit has obs_weights
  sizes <- sort(table(obs$lineage), decreasing = TRUE)
  sizes <- sizes[sizes >= min_n]
  # With weights, the top lineages are the heaviest; min_n still counts
  # observations.
  if (!is.null(wt)) {
    sizes <- sizes[order(-tapply(wt, obs$lineage, sum)[names(sizes)])]
  }
  ids <- utils::head(as.integer(names(sizes)), top)

  ev <- marks_at_last_seen(lineage_events(fit, data, min_n = min_n), fit)
  ev <- ev[ev$lineage %in% ids & ev$event != "present", ]

  # Order by descent: roots by first slice, each lineage followed by its
  # children (and theirs).
  first <- tapply(obs$slice, obs$lineage, min)[as.character(ids)]
  ids <- ids[order(first, ids)]
  parent <- stats::setNames(rep(NA_integer_, length(ids)), ids)
  born <- ev[ev$event %in% c("split", "offshoot") & ev$other %in% ids, ]
  parent[as.character(born$lineage)] <- born$other
  stacked <- integer()
  visit <- function(l) {
    if (l %in% stacked) {
      return(invisible())
    }
    stacked <<- c(stacked, l)
    for (k in ids[!is.na(parent) & parent == l]) {
      visit(k)
    }
  }
  for (r in ids[is.na(parent)]) {
    visit(r)
  }
  for (l in ids) {
    visit(l)
    # anything left (a parent that is its own descendant cannot happen, but be
    # safe)
  }

  slice_f <- factor(obs$slice, levels = seq_len(n_slices))
  per_slice <- if (is.null(wt)) {
    function(keep) as.numeric(table(slice_f[keep]))
  } else {
    function(keep) as.numeric(tapply(wt[keep], slice_f[keep], sum, default = 0))
  }
  total <- per_slice(rep(TRUE, nrow(obs)))
  m <- matrix(0, n_slices, length(stacked))
  for (j in seq_along(stacked)) {
    m[, j] <- per_slice(obs$lineage == stacked[j])
  }
  other <- total - rowSums(m)
  if (!is.null(wt)) {
    other[abs(other) < 1e-9 * max(1, total)] <- 0
  } # rounding left by summing weights
  has_other <- any(other > 0)
  if (has_other) {
    m <- cbind(other, m)
  }

  groups <- data.frame(
    group = c(if (has_other) "other", as.character(stacked)),
    lineage = c(if (has_other) NA_integer_, stacked),
    name = c(
      if (has_other) "other",
      if (length(stacked)) lineage_names(fit, stacked)
    ),
    stringsAsFactors = FALSE
  )
  colnames(m) <- groups$group

  ymax <- m
  for (j in seq_len(ncol(m))[-1]) {
    ymax[, j] <- ymax[, j - 1] + m[, j]
  }
  ymin <- ymax - m
  centre <- (ymin + ymax) / 2

  bands <- data.frame(
    group = rep(groups$group, each = n_slices),
    slice = rep(seq_len(n_slices), ncol(m)),
    at = rep(mid, ncol(m)),
    n = as.vector(m),
    ymin = as.vector(ymin),
    ymax = as.vector(ymax),
    stringsAsFactors = FALSE
  )

  # Merges: from the merged lineage's last slice with observations (up to the
  # merge) to the next slice of the lineage it joined. Its end there is a merge,
  # not a death.
  merges <- ev[ev$event == "merge", ]
  links <- data.frame(x0 = mid[0], y0 = numeric(), x1 = mid[0], y1 = numeric())
  merge_marks <- data.frame(
    slice = integer(),
    event = character(),
    lineage = integer()
  )
  not_dead <- character()
  for (i in seq_len(nrow(merges))) {
    l <- as.character(merges$lineage[i])
    own <- which(m[, l] > 0 & seq_len(n_slices) <= merges$slice[i])
    a <- if (length(own) > 0) max(own) else merges$slice[i]
    b <- min(a + 1, n_slices)
    merge_marks <- rbind(
      merge_marks,
      data.frame(slice = a, event = "merge", lineage = merges$lineage[i])
    )
    not_dead <- c(not_dead, paste(l, a))
    into <- as.character(merges$other[i])
    if (into %in% groups$group) {
      links <- rbind(
        links,
        data.frame(
          x0 = mid[a],
          y0 = centre[a, l],
          x1 = mid[b],
          y1 = centre[b, into]
        )
      )
    }
  }

  # Births, splits, offshoots and returns are marked where the band starts to
  # widen (the slice before), deaths where it has narrowed to nothing (the slice
  # after): on the band's edge, at zero width.
  starts <- ev[ev$event %in% c("birth", "split", "offshoot", "return"), ]
  deaths <- ev[
    ev$event == "death" & !paste(ev$lineage, ev$slice) %in% not_dead,
  ]
  marks <- rbind(
    data.frame(
      slice = starts$slice - 1L,
      event = starts$event,
      lineage = starts$lineage
    ),
    data.frame(
      slice = deaths$slice + 1L,
      event = deaths$event,
      lineage = deaths$lineage
    ),
    stringsAsFactors = FALSE
  )
  marks <- marks[marks$slice >= 1 & marks$slice <= n_slices, ]
  pos <- cbind(marks$slice, match(as.character(marks$lineage), groups$group))
  marks$at <- mid[marks$slice]
  marks$y <- ymin[pos]
  if (nrow(merge_marks) > 0) {
    merge_marks$at <- mid[merge_marks$slice]
    merge_marks$y <- centre[cbind(
      merge_marks$slice,
      match(as.character(merge_marks$lineage), groups$group)
    )]
    marks <- rbind(marks, merge_marks)
  }
  rownames(marks) <- NULL

  # Label each band where it is widest, if it is wide enough to hold a label.
  width <- ymax - ymin
  top_y <- max(ymax, 1)
  widest <- if (ncol(m) > 0) apply(width, 2, which.max) else integer()
  labels <- data.frame(
    at = mid[widest],
    y = centre[cbind(widest, seq_along(widest))],
    name = groups$name,
    stringsAsFactors = FALSE
  )
  labels <- labels[width[cbind(widest, seq_along(widest))] >= 0.06 * top_y, ]

  list(
    groups = groups,
    bands = bands,
    marks = marks,
    links = links,
    labels = labels,
    top = top_y,
    ylab = if (is.null(wt)) "Observations" else "Weighted observations"
  )
}

flow_fill <- function(groups, col) {
  k <- sum(!is.na(groups$lineage))
  col <- if (is.null(col)) lineage_colours(k) else rep_len(col, k)
  c(if (anyNA(groups$lineage)) "grey85", col)
}

flow_shapes <- c(
  birth = 16,
  split = 17,
  offshoot = 2,
  `return` = 1,
  merge = 15,
  death = 4
)

plot_flow <- function(x, data, top, col, min_n, ...) {
  fl <- flow_table(x, data, top, min_n)
  g <- fl$groups
  b <- fl$bands
  fill <- flow_fill(g, col)
  days <- x$params$slice_days

  old <- graphics::par(mar = pmax(graphics::par("mar"), c(5, 4, 3, 1)))
  on.exit(graphics::par(old))
  graphics::plot(
    NA,
    xlim = range(x$slices$from) + c(0, days),
    ylim = c(0, fl$top),
    xaxt = "n",
    xlab = "Slice starting",
    ylab = fl$ylab,
    ...
  )
  date_axis(x$slices$from)
  flux_starts <- x$slices$from[x$slices$flux]
  if (length(flux_starts) > 0) {
    graphics::rect(
      flux_starts,
      0,
      flux_starts + days,
      fl$top * 1.04,
      col = "grey92",
      border = NA
    )
  }
  for (i in seq_len(nrow(g))) {
    s <- b[b$group == g$group[i], ]
    graphics::polygon(
      c(s$at, rev(s$at)),
      c(s$ymax, rev(s$ymin)),
      col = fill[i],
      border = NA
    )
  }
  if (nrow(fl$links) > 0) {
    graphics::arrows(
      fl$links$x0,
      fl$links$y0,
      fl$links$x1,
      fl$links$y1,
      length = 0.06,
      lty = 2,
      col = "grey20"
    )
  }
  graphics::points(
    fl$marks$at,
    fl$marks$y,
    pch = flow_shapes[fl$marks$event],
    cex = 0.9
  )
  if (nrow(fl$labels) > 0) {
    graphics::text(fl$labels$at, fl$labels$y, fl$labels$name, cex = 0.7)
  }
  graphics::legend(
    "bottom",
    inset = c(0, 1),
    legend = names(flow_shapes),
    pch = flow_shapes,
    bty = "n",
    cex = 0.75,
    horiz = TRUE,
    xpd = TRUE
  )
}

gg_flow <- function(fit, data, top, col, min_n) {
  fl <- flow_table(fit, data, top, min_n)
  g <- fl$groups
  b <- fl$bands
  b$name <- factor(g$name[match(b$group, g$group)], levels = g$name)
  fill <- stats::setNames(flow_fill(g, col), g$name)
  days <- fit$params$slice_days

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
    ggplot2::geom_ribbon(
      data = b,
      ggplot2::aes(
        x = .data$at,
        ymin = .data$ymin,
        ymax = .data$ymax,
        fill = .data$name,
        group = .data$name
      ),
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = fill)
  if (nrow(fl$links) > 0) {
    p <- p +
      ggplot2::geom_segment(
        data = fl$links,
        ggplot2::aes(
          x = .data$x0,
          y = .data$y0,
          xend = .data$x1,
          yend = .data$y1
        ),
        linetype = "dashed",
        colour = "grey20",
        arrow = ggplot2::arrow(length = ggplot2::unit(0.08, "inches"))
      )
  }
  p +
    ggplot2::geom_point(
      data = fl$marks,
      ggplot2::aes(.data$at, .data$y, shape = .data$event)
    ) +
    ggplot2::scale_shape_manual(values = flow_shapes, name = NULL) +
    ggplot2::geom_text(
      data = fl$labels,
      ggplot2::aes(.data$at, .data$y, label = .data$name),
      size = 2.6
    ) +
    ggplot2::labs(x = "Slice starting", y = fl$ylab) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}
