# Plots, events, signature items and summary(). The plots are checked by drawing
# them to a null device (and, with ggplot2, by building them); the tables behind
# them are checked against the simulation.

sim_p <- simulate_lineages(
  weeks = 14,
  obs_per_week = 60,
  births = 6,
  offshoots = 10,
  flux_week = 12,
  seed = 4
)
fit_p <- lineage_fit(
  sim_p$data,
  sim_p$info$date,
  sim_p$info$label,
  item_weights = sim_p$item_weights,
  part_weights = sim_p$part_weights,
  flux_dates = sim_p$flux_date,
  holdout = seq_len(nrow(sim_p$info)) %% 6 == 0
)
var_p <- lineage_variants(
  fit_p,
  sim_p$data,
  sim_p$item_weights,
  sim_p$part_weights
)

# The fitted lineage that holds most of a planted lineage's observations.
fitted_as <- function(planted) {
  l <- fit_p$obs$lineage[sim_p$info$lineage == planted]
  as.integer(names(which.max(table(l))))
}

draws <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  force(expr)
}

test_that("events find the birth, the offshoot's split from its parent, and nothing before slice 1", {
  ev <- lineage_events(fit_p, sim_p$data)
  expect_named(
    ev,
    c(
      "slice",
      "date",
      "event",
      "lineage",
      "other",
      "distance",
      "last_seen",
      "label"
    )
  )
  expect_true(all(
    ev$event %in%
      c("present", "birth", "split", "offshoot", "merge", "return", "death")
  ))
  # The plain Gibbs fit never splits: new lineages are births or (inferred)
  # offshoots.
  expect_null(fit_p$splits)
  expect_false(any(ev$event == "split"))
  expect_true(all(ev$slice >= 1 & ev$slice <= nrow(fit_p$slices)))
  expect_equal(ev$date, fit_p$slices$from[ev$slice])
  expect_false(is.unsorted(ev$slice))

  # Two lineages are planted after the start: one born from nothing (week 6),
  # then the offshoot of a live lineage (week 10). The offshoot is found as one,
  # close to its parent; the other is a plain birth.
  first_seen <- sort(tapply(sim_p$info$date, sim_p$info$lineage, min))
  born <- fitted_as(names(first_seen)[length(first_seen) - 1])
  offshoot <- fitted_as(names(first_seen)[length(first_seen)])
  expect_equal(
    ev$event[ev$lineage == born & ev$event %in% c("birth", "offshoot")],
    "birth"
  )
  split <- ev[ev$lineage == offshoot & ev$event %in% c("birth", "offshoot"), ]
  expect_equal(split$event, "offshoot")
  expect_lte(split$distance, 0.65)
  expect_true(
    split$other %in% fit_p$obs$lineage[fit_p$obs$slice == split$slice - 1]
  )

  # Every big lineage appears once as present, birth or offshoot.
  starts <- ev[ev$event %in% c("present", "birth", "offshoot"), ]
  expect_false(anyDuplicated(starts$lineage) > 0)
  expect_setequal(starts$lineage, lineages(fit_p, min_n = 5)$lineage)

  # Without data the same lineages start, offshoots found by label instead.
  no_data <- lineage_events(fit_p)
  expect_setequal(
    no_data$lineage[no_data$event %in% c("birth", "offshoot")],
    ev$lineage[ev$event %in% c("birth", "offshoot")]
  )
})

test_that("with split-merge, the sampler's own splits are recorded and come out as split events", {
  # Items only: without labels to place it, the offshoot is opened by a split of
  # its parent.
  sm <- lineage_fit(
    sim_p$data,
    sim_p$info$date,
    item_weights = sim_p$item_weights,
    part_weights = sim_p$part_weights,
    split_merge = 20,
    split_guard = NULL
  )
  expect_named(sm$splits, c("slice", "lineage", "parent"))
  expect_gte(
    sm$split_merge$taken[sm$split_merge$move == "split"],
    nrow(sm$splits)
  )

  first_seen <- sort(tapply(sim_p$info$date, sim_p$info$lineage, min))
  in_fit <- function(planted) {
    l <- sm$obs$lineage[sim_p$info$lineage == planted]
    as.integer(names(which.max(table(l))))
  }
  offshoot <- in_fit(names(first_seen)[length(first_seen)])
  expect_true(offshoot %in% sm$splits$lineage)
  parent <- sm$splits$parent[sm$splits$lineage == offshoot]
  expect_true(all(
    parent %in% sm$obs$lineage[sm$obs$slice == min(sm$splits$slice) - 1]
  ))

  # Each recorded lineage has observations in the slice of its split, and none
  # before it.
  for (r in seq_len(nrow(sm$splits))) {
    own <- sm$obs$slice[
      !is.na(sm$obs$lineage) & sm$obs$lineage == sm$splits$lineage[r]
    ]
    expect_equal(min(own), sm$splits$slice[r])
  }

  ev <- lineage_events(sm, sim_p$data, min_n = 1)
  expect_setequal(ev$lineage[ev$event == "split"], unique(sm$splits$lineage))
  expect_equal(
    ev$other[ev$event == "split" & ev$lineage == offshoot],
    parent[1]
  )
  expect_false(any(ev$event == "offshoot" & ev$lineage %in% sm$splits$lineage))
  expect_identical(
    draws(plot(sm, "timeline", data = sim_p$data, min_n = 1)),
    sm
  )
})

test_that("merges of a fit come out as merge events, and the timeline draws them", {
  skip_if_not_installed("jsonlite")
  g <- read_golden("merge-off")
  merged <- lineage_fit(
    g$data,
    g$date,
    label = g$name,
    item_weights = g$item_weights,
    part_weights = g$part_weights,
    merge = TRUE,
    merge_names = NULL
  )
  expect_gt(nrow(merged$merges), 0)
  ev <- lineage_events(merged, min_n = 1)
  m <- ev[ev$event == "merge", ]
  expect_equal(nrow(m), nrow(merged$merges))
  expect_setequal(
    paste(m$slice, m$lineage, m$other),
    paste(merged$merges$slice, merged$merges$merged, merged$merges$into)
  )
  expect_identical(draws(plot(merged, "timeline", min_n = 1)), merged)

  # The flow draws each merge between two drawn lineages as one link, and marks
  # it rather than a death.
  fl <- flow_table(merged, NULL, top = 1000, min_n = 1)
  drawn <- m$lineage %in% fl$groups$lineage & m$other %in% fl$groups$lineage
  expect_equal(nrow(fl$links), sum(drawn))
  expect_equal(sum(fl$marks$event == "merge"), nrow(m))
  expect_identical(draws(plot(merged, "flow", min_n = 1)), merged)
  expect_match(capture.output(print(summary(merged))), "merges", all = FALSE)
})

test_that("the flow stacks every observation and grows new lineages out of their parents", {
  fl <- flow_table(fit_p, sim_p$data, top = 1000, min_n = 5)
  n_slices <- nrow(fit_p$slices)
  b <- fl$bands
  expect_equal(b$ymax - b$ymin, b$n)
  expect_equal(nrow(b), n_slices * nrow(fl$groups))

  # Each slice's bands stack up to its fitted observations, and the lineages are
  # the fit's big ones.
  fitted <- fit_p$obs$slice[!is.na(fit_p$obs$lineage)]
  expect_equal(
    unname(as.vector(tapply(b$ymax, b$slice, max))),
    as.numeric(table(factor(fitted, levels = seq_len(n_slices))))
  )
  expect_setequal(
    stats::na.omit(fl$groups$lineage),
    lineages(fit_p, min_n = 5)$lineage
  )
  # "other", if any, is the bottom band
  expect_false(anyNA(fl$groups$lineage[-1]))

  # A lineage that branched off sits above its parent, and every mark of a start
  # or a death is on its band's edge where the band has no width.
  ev <- lineage_events(fit_p, sim_p$data)
  off <- ev[ev$event == "offshoot", ]
  expect_gt(nrow(off), 0)
  at <- function(l) match(as.character(l), fl$groups$group)
  expect_true(all(at(off$lineage) > at(off$other)))
  edge <- fl$marks[fl$marks$event != "merge", ]
  expect_gt(nrow(edge), 0)
  width <- b$n[match(paste(edge$lineage, edge$slice), paste(b$group, b$slice))]
  expect_equal(width, rep(0, nrow(edge)))

  # Only the `top` biggest get bands of their own.
  small <- flow_table(fit_p, sim_p$data, top = 3, min_n = 5)
  expect_setequal(
    stats::na.omit(small$groups$lineage),
    utils::head(lineages(fit_p, min_n = 5)$lineage, 3)
  )
  expect_true(all(small$marks$lineage %in% small$groups$lineage))
})

test_that("signature items set a lineage apart and leave out low-weight items and parts", {
  sig <- signature_items(fit_p, sim_p$data, top = 4)
  expect_named(sig, c("lineage", "item", "share", "others", "score"))
  expect_true(all(sig$score > 0))
  expect_equal(sig$score, sig$share - sig$others)
  expect_true(all(
    sig$share >= 0 & sig$share <= 1 & sig$others >= 0 & sig$others <= 1
  ))
  expect_true(all(table(sig$lineage) <= 4))
  expect_false(any(sig$item %in% names(sim_p$item_weights)))
  expect_false(any(grepl("secondary", sig$item)))
  # Biggest lineage first.
  expect_equal(sig$lineage[1], lineages(fit_p)$lineage[1])

  # The share is the share of the lineage's observations that hold the item.
  l <- sig$lineage[1]
  ids <- fit_p$obs$obs[!is.na(fit_p$obs$lineage) & fit_p$obs$lineage == l]
  rows <- sim_p$data[
    sim_p$data$obs %in%
      ids &
      sim_p$data$item == sig$item[1] &
      sim_p$data$count > 0,
  ]
  expect_equal(sig$share[1], length(unique(rows$obs)) / length(ids))

  by_variant <- signature_items(fit_p, sim_p$data, variants = var_p, top = 3)
  expect_true("variant" %in% names(by_variant))
  split <- var_p$variants$lineage[var_p$variants$variant > 1]
  expect_true(all(by_variant$lineage %in% split))
})

test_that("item drift and variant shares are well formed", {
  l <- lineages(fit_p)$lineage[1]
  d <- item_drift(fit_p, sim_p$data, l, top = 6)
  expect_equal(ncol(d$mix), 6)
  expect_equal(nrow(d$mix), length(d$from_first))
  expect_true(is.na(d$from_first[1]) && is.na(d$from_last[1]))
  expect_true(all(d$from_first[-1] >= 0 & d$from_first[-1] <= 1))
  expect_equal(sum(d$n), sum(fit_p$obs$lineage == l, na.rm = TRUE))
  expect_error(item_drift(fit_p, sim_p$data, 9999), "no observations")

  v <- variant_shares(fit_p, var_p, l)
  expect_equal(nrow(v), nrow(fit_p$slices))
  live <- attr(v, "n") > 0
  expect_equal(unname(rowSums(v)[live]), rep(1, sum(live)))
  expect_equal(unname(rowSums(v)[!live]), rep(0, sum(!live)))
})

test_that("slice diagnostics add up", {
  d <- slice_diagnostics(fit_p)
  expect_equal(nrow(d), nrow(fit_p$slices))
  expect_equal(sum(d$new), length(unique(stats::na.omit(fit_p$obs$lineage))))
  expect_true(all(d$top_share > 0 & d$top_share <= 1, na.rm = TRUE))
  expect_equal(mean(d$ahead, na.rm = TRUE) > -Inf, TRUE)
  expect_null(slice_diagnostics(lineage_fit(sim_p$data, sim_p$info$date))$ahead)
})

test_that("every view draws with base graphics", {
  for (args in list(
    list(),
    list(style = "stacked"),
    list("timeline"),
    list("timeline", data = sim_p$data),
    list("flow"),
    list("flow", data = sim_p$data, top = 4),
    list("variants", variants = var_p),
    list("signature", data = sim_p$data),
    list("signature", data = sim_p$data, variants = var_p),
    list("drift", data = sim_p$data),
    list("diagnostics")
  )) {
    expect_identical(draws(do.call(plot, c(list(fit_p), args))), fit_p)
  }
  runs <- lineage_seeds(
    sim_p$data,
    sim_p$info$date,
    sim_p$info$label,
    seeds = 1:2
  )
  expect_identical(draws(plot_seeds(runs)), runs)
  expect_error(plot(fit_p, "drift"), "`data` is needed")
  expect_error(plot(fit_p, "variants"), "`variants` is needed")
})

test_that("every view builds with ggplot2", {
  skip_if_not_installed("ggplot2")
  for (args in list(
    list(),
    list(style = "stacked"),
    list("timeline", data = sim_p$data),
    list("flow", data = sim_p$data),
    list("flow", top = 3),
    list("variants", variants = var_p),
    list("signature", data = sim_p$data),
    list("signature", data = sim_p$data, variants = var_p),
    list("drift", data = sim_p$data),
    list("diagnostics")
  )) {
    p <- do.call(ggplot2::autoplot, c(list(fit_p), args))
    expect_s3_class(p, "ggplot")
    expect_no_error(draws(ggplot2::ggplot_build(p)))
  }
  shares <- ggplot2::autoplot(fit_p)
  expect_equal(length(unique(shares$data$group)), min(8, nrow(lineages(fit_p))))
})

test_that("summary() reports lineages, events, top lineages, settings and diagnostics", {
  s <- summary(fit_p, data = sim_p$data, variants = var_p, top = 3)
  expect_s3_class(s, "summary.lineage_fit")
  expect_equal(s$overview$lineages, nrow(lineages(fit_p)))
  expect_equal(s$overview$held_out, nrow(fit_p$heldout))
  expect_equal(
    s$overview$variants,
    sum(tapply(var_p$variants$variant, var_p$variants$lineage, max))
  )
  expect_equal(nrow(s$top), 3)
  expect_equal(s$top$lineage, utils::head(lineages(fit_p)$lineage, 3))
  expect_true(all(nzchar(s$top$signature)))
  expect_equal(sum(s$event_counts), sum(s$events$event != "present"))
  expect_equal(s$settings$carry, 500)
  expect_named(s$diagnostics$heldout, c("ahead", "within"))

  out <- capture.output(print(s))
  expect_true(any(grepl("^Events", out)))
  expect_true(any(grepl("^Signature items", out)))
  expect_true(any(grepl("held out: mean log predictive", out)))

  plain <- capture.output(print(summary(lineage_fit(
    sim_p$data,
    sim_p$info$date
  ))))
  expect_false(any(grepl("Signature", plain)))
})

test_that("the cluster map places observations of one lineage together", {
  m <- cluster_map(fit_p, sim_p$data)
  expect_named(m, c("obs", "x", "y", "lineage", "slice", "date", "label"))
  expect_equal(nrow(m), sum(!is.na(fit_p$obs$lineage)))
  expect_length(attr(m, "explained"), 2)
  expect_true(all(attr(m, "explained") > 0))

  # Points of the same lineage are closer, on average, than points of different
  # lineages.
  d <- as.matrix(stats::dist(m[, c("x", "y")]))
  same <- outer(m$lineage, m$lineage, "==")
  expect_lt(mean(d[same & upper.tri(d)]), mean(d[!same & upper.tri(d)]) / 2)

  # The same data gives the same map, signs included.
  expect_identical(cluster_map(fit_p, sim_p$data), m)

  window <- cluster_map(fit_p, sim_p$data, slices = 10:12)
  expect_true(all(window$slice %in% 10:12))
  with_variants <- cluster_map(fit_p, sim_p$data, variants = var_p)
  expect_true("variant" %in% names(with_variants))

  expect_identical(draws(plot_clusters(fit_p, sim_p$data)), fit_p)
  expect_identical(
    draws(plot(
      fit_p,
      "clusters",
      data = sim_p$data,
      slices = 10:12,
      labels = FALSE
    )),
    fit_p
  )
  expect_identical(
    draws(plot(fit_p, "clusters", data = sim_p$data, variants = var_p)),
    fit_p
  )
  expect_error(plot(fit_p, "clusters"), "`data` is needed")
  skip_if_not_installed("ggplot2")
  p <- ggplot2::autoplot(fit_p, "clusters", data = sim_p$data, slices = 10:12)
  expect_s3_class(p, "ggplot")
  expect_no_error(draws(ggplot2::ggplot_build(p)))
})
