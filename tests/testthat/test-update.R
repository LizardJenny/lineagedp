# lineage_update(): with forward smoothing (the default), a fit continued with
# later observations must be, bit for bit, the fit of all the observations at
# once, new items and new labels included.

# Simulated data with births, offshoots and drift, so later weeks bring items
# and labels earlier weeks don't have.
update_data <- function(weeks = 12, per_week = 40, seed = 3, flux_week = 7) {
  sim <- simulate_lineages(
    weeks = weeks,
    obs_per_week = per_week,
    flux_week = flux_week,
    births = c(4, 8),
    offshoots = 6,
    seed = seed
  )
  d <- stats::setNames(as.Date(sim$info$date), sim$info$obs)
  list(
    data = sim$data,
    date = d,
    label = stats::setNames(sim$info$label, sim$info$obs),
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    flux_date = sim$flux_date,
    t0 = min(d)
  )
}

fit_tables <- c(
  "obs",
  "slices",
  "clusters",
  "heldout",
  "merges",
  "splits",
  "split_merge",
  "restarts"
)

# A continued fit lists the earlier observations, then the new ones; one fit
# lists them in the data's order. Where a cut splits the data's weeks (slices
# shorter than a week), the two orders differ, so rows are compared in the full
# fit's order.
expect_same_fit <- function(a, b) {
  b$obs <- b$obs[match(a$obs$obs, b$obs$obs), ]
  if (!is.null(b$heldout)) {
    b$heldout <- b$heldout[match(a$heldout$obs, b$heldout$obs), ]
  }
  for (k in fit_tables) {
    x <- a[[k]]
    y <- b[[k]]
    if (is.data.frame(x)) {
      rownames(x) <- NULL
    }
    if (is.data.frame(y)) {
      rownames(y) <- NULL
    }
    expect_identical(
      y,
      x,
      label = paste0("update$", k),
      expected.label = paste0("full$", k)
    )
  }
  expect_identical(b$params$vocabulary, a$params$vocabulary)
  expect_identical(b$params$labels_used, a$params$labels_used)
  expect_identical(b$state$sampler, a$state$sampler)
}

# Fit everything at once, and fit the observations before the first cut then add
# the rest cut by cut. `cuts` are in weeks from the first day, or in days with
# `cut_days`; they must fall on slice boundaries.
update_vs_full <- function(
  u,
  cuts,
  ...,
  label = u$label,
  holdout = NULL,
  cut_days = FALSE
) {
  args <- list(
    ...,
    label = label,
    item_weights = u$item_weights,
    part_weights = u$part_weights
  )
  full <- do.call(lineage_fit, c(list(u$data, u$date, holdout = holdout), args))
  bounds <- c(u$t0 + (if (cut_days) 1 else 7) * cuts, Inf)
  part <- function(lo, hi) {
    ids <- names(u$date)[u$date >= lo & u$date < hi]
    u$data[u$data$obs %in% ids, ]
  }
  fit <- do.call(
    lineage_fit,
    c(list(part(-Inf, bounds[1]), u$date, holdout = holdout), args)
  )
  for (j in seq_along(cuts)) {
    fit <- lineage_update(
      fit,
      part(bounds[j], bounds[j + 1]),
      u$date,
      label = label,
      holdout = holdout
    )
  }
  list(full = full, update = fit)
}

test_that("later weeks bring new items and labels in the test data", {
  u <- update_data()
  early <- names(u$date)[u$date < u$t0 + 42]
  key <- paste(u$data$part, u$data$item)
  expect_gt(
    length(setdiff(key[!u$data$obs %in% early], key[u$data$obs %in% early])),
    0
  )
  lab <- stats::na.omit(u$label)
  expect_gt(
    length(setdiff(lab[!names(lab) %in% early], lab[names(lab) %in% early])),
    0
  )
})

test_that("fit then update is the fit of everything, bit for bit, across settings", {
  u <- update_data()
  cases <- list(
    defaults = list(),
    no_labels = list(label = NULL),
    min_label_1 = list(min_label = 1),
    flux_dates = list(flux_dates = u$flux_date),
    split_merge = list(split_merge = 5),
    split_merge_unguarded = list(split_merge = 5, split_guard = NULL),
    merge = list(merge = TRUE),
    merge_loose = list(
      merge = TRUE,
      merge_cos = 0.3,
      merge_margin = -30,
      merge_min_weeks = 1
    ),
    merge_names = list(merge = TRUE, merge_names = 0.5, merge_window = 4),
    flux_detect = list(flux_detect = 0.1),
    carry_asked = list(carry_items = "asked"),
    dormant = list(dormant_half_life = 7),
    dormant_flux = list(dormant_half_life = 14, flux_detect = 0.1),
    dormant_asked = list(dormant_half_life = 7, carry_items = "asked"),
    greedy = list(greedy = 2),
    group_start_off = list(group_start = FALSE),
    label_accuracy = list(label_accuracy = 0.8),
    label_accuracy_strength = list(label_accuracy = 0.8, label_strength = 4),
    label_accuracy_drift = list(
      label_accuracy = c(0.8, `Amber Alpha` = 0.6),
      label_accuracy_half_life = 30
    ),
    settings = list(
      carry = 200,
      alpha = 1,
      half_life = 14,
      sweeps = 10,
      seed = 7,
      label_weight = 0.5
    )
  )
  for (nm in names(cases)) {
    case <- cases[[nm]]
    label <- if ("label" %in% names(case)) case$label else u$label
    case$label <- NULL
    r <- do.call(
      update_vs_full,
      c(list(u, cuts = 6), case, list(label = label))
    )
    expect_same_fit(r$full, r$update)
  }
})

test_that("updating in several steps, one slice at a time, is the same as one fit", {
  u <- update_data(seed = 5)
  for (case in list(
    list(),
    list(merge = TRUE),
    list(split_merge = 3),
    list(flux_detect = 0.2),
    list(carry_items = "asked"),
    list(label_accuracy = 0.7)
  )) {
    r <- do.call(
      update_vs_full,
      c(list(u, cuts = c(1, 3, 4, 5, 6, 8, 11)), case)
    )
    expect_same_fit(r$full, r$update)
    expect_length(r$update$params$updates, 7)
  }
})

test_that("held-out observations score the same in an update as in one fit", {
  u <- update_data(seed = 8)
  set.seed(1)
  held <- stats::setNames(stats::runif(length(u$date)) < 0.15, names(u$date))
  for (case in list(
    list(),
    list(flux_detect = 0.1),
    list(carry_items = "asked")
  )) {
    r <- do.call(
      update_vs_full,
      c(list(u, cuts = c(4, 9)), case, list(holdout = held))
    )
    expect_same_fit(r$full, r$update)
    expect_true(sum(!is.na(r$update$heldout$ahead)) > 0)
  }
})

test_that("card pools and per-slice flux priors update the same as one fit", {
  u <- update_data(seed = 12)
  items <- unique(as.character(u$data$item))
  pool <- data.frame(
    item = items[seq_along(items) %% 3 == 0],
    start = format(u$t0 + 21),
    end = format(u$t0 + 200)
  )
  # The pool with and without a mass.
  for (mass in list(NULL, 2)) {
    r <- update_vs_full(
      u,
      cuts = 5,
      flux_detect = 0.1,
      flux_pool = pool,
      flux_pool_mass = mass
    )
    expect_same_fit(r$full, r$update)
  }
  # The per-slice prior given in two parts, before and after the cut.
  starts <- format(u$t0 + 7 * (0:11))
  prior <- stats::setNames(rep(c(0.05, 0.3), 6), starts)
  full <- lineage_fit(
    u$data,
    u$date,
    u$label,
    flux_detect = 0.1,
    flux_prior = prior
  )
  early <- names(u$date)[u$date < u$t0 + 35]
  fit <- lineage_fit(
    u$data[u$data$obs %in% early, ],
    u$date,
    u$label,
    flux_detect = 0.1,
    flux_prior = prior[1:5]
  )
  up <- lineage_update(
    fit,
    u$data[!u$data$obs %in% early, ],
    u$date,
    u$label,
    flux_prior = prior[6:12]
  )
  expect_same_fit(full, up)
})

test_that("gaps, other slice lengths, origins and label bags update the same as one fit", {
  u <- update_data(seed = 11)
  # Leave weeks 6 to 8 empty, so the update starts after empty slices that the
  # lineages decay through.
  gap <- names(u$date)[u$date >= u$t0 + 35 & u$date < u$t0 + 56]
  u$data <- u$data[!u$data$obs %in% gap, ]
  u$date <- u$date[!names(u$date) %in% gap]
  u$label <- u$label[!names(u$label) %in% gap]
  r <- update_vs_full(u, cuts = 5)
  expect_same_fit(r$full, r$update)
  expect_true(any(r$update$slices$n == 0))

  r <- update_vs_full(
    u,
    cuts = c(14, 62),
    cut_days = TRUE,
    slice_days = 3,
    origin = u$t0 - 1,
    half_life = 5
  )
  expect_same_fit(r$full, r$update)

  bags <- lapply(u$label, function(l) {
    if (is.na(l)) character(0) else c(l, substr(l, 1, 4))
  })
  r <- update_vs_full(u, cuts = c(4, 9), label = bags)
  expect_same_fit(r$full, r$update)
})

test_that("rows in any order: tokens are numbered by the slice they first appear in", {
  u <- update_data(seed = 13)
  set.seed(2)
  u$data <- u$data[sample(nrow(u$data)), ]
  r <- update_vs_full(u, cuts = c(3, 7))
  expect_same_fit(r$full, r$update)
})

test_that("a fit saved to disk and read back updates the same", {
  u <- update_data(seed = 2)
  old <- u$data[u$data$obs %in% names(u$date)[u$date < u$t0 + 42], ]
  new <- u$data[!u$data$obs %in% old$obs, ]
  fit <- lineage_fit(
    old,
    u$date,
    u$label,
    u$item_weights,
    u$part_weights,
    merge = TRUE,
    split_merge = 3
  )
  path <- tempfile(fileext = ".rds")
  saveRDS(fit, path)
  back <- readRDS(path)
  expect_same_fit(
    lineage_update(fit, new, u$date, u$label),
    lineage_update(back, new, u$date, u$label)
  )
  full <- lineage_fit(
    u$data,
    u$date,
    u$label,
    u$item_weights,
    u$part_weights,
    merge = TRUE,
    split_merge = 3
  )
  expect_same_fit(full, lineage_update(back, new, u$date, u$label))
})

test_that("an update of a fit with restarts continues every run and picks again, as one fit does", {
  u <- update_data(seed = 4)
  for (cuts in list(6, c(2, 5, 9))) {
    r <- update_vs_full(u, cuts = cuts, restarts = 3, seed = 3)
    expect_same_fit(r$full, r$update)
    expect_identical(r$update$params$seed, 3)
    expect_identical(r$update$params$restarts, 3)
    expect_length(r$update$runs, 3)
  }
})

test_that("an update keeps the earlier observations' lineages and goes on numbering from them", {
  u <- update_data(seed = 6)
  old <- u$data[u$data$obs %in% names(u$date)[u$date < u$t0 + 42], ]
  new <- u$data[!u$data$obs %in% old$obs, ]
  fit <- lineage_fit(old, u$date, u$label)
  up <- lineage_update(fit, new, u$date, u$label)
  expect_identical(up$obs[seq_len(nrow(fit$obs)), ], fit$obs)
  expect_identical(up$slices[seq_len(nrow(fit$slices)), ], fit$slices)
  expect_identical(up$obs$obs, c(fit$obs$obs, unique(new$obs)))
  expect_true(all(
    up$obs$slice[-seq_len(nrow(fit$obs))] > max(fit$slices$slice)
  ))
  expect_gt(up$params$vocabulary, fit$params$vocabulary)
  expect_gt(length(up$params$labels_used), length(fit$params$labels_used))
  expect_identical(
    up$params$labels_used[seq_along(fit$params$labels_used)],
    fit$params$labels_used
  )
  expect_s3_class(lineages(up), "data.frame")
  expect_false(is.null(lineage_shares(up)))
})

test_that("forward smoothing: no slice depends on later data", {
  u <- update_data(seed = 7)
  full <- lineage_fit(u$data, u$date, u$label, split_merge = 3)
  for (w in c(3, 6, 9)) {
    early <- names(u$date)[u$date < u$t0 + 7 * w]
    part <- lineage_fit(
      u$data[u$data$obs %in% early, ],
      u$date,
      u$label,
      split_merge = 3
    )
    a <- full$obs[full$obs$obs %in% early, ]
    rownames(a) <- NULL
    expect_identical(
      part$obs[match(a$obs, part$obs$obs), ],
      a,
      ignore_attr = TRUE
    )
    expect_identical(full$slices[seq_len(w), ], part$slices)
  }
})

test_that("smoothing = 'all' is the earlier model and cannot be updated", {
  u <- update_data(weeks = 6, seed = 1)
  early <- names(u$date)[u$date < u$t0 + 21]
  old <- u$data[u$data$obs %in% early, ]
  new <- u$data[!u$data$obs %in% early, ]
  all <- lineage_fit(old, u$date, u$label, smoothing = "all")
  expect_identical(all$params$smoothing, "all")
  expect_error(lineage_update(all, new, u$date, u$label), "smoothing")
  # With every observation in one slice, the two smoothings are the same model.
  one <- lineage_fit(old, u$date, u$label, slice_days = 400, seed = 2)
  one_all <- lineage_fit(
    old,
    u$date,
    u$label,
    slice_days = 400,
    seed = 2,
    smoothing = "all"
  )
  expect_identical(one$obs, one_all$obs)
  expect_identical(one$slices, one_all$slices)
})

test_that("lineage_update() refuses what it cannot continue", {
  u <- update_data(weeks = 6, seed = 1)
  old <- u$data[u$data$obs %in% names(u$date)[u$date < u$t0 + 21], ]
  new <- u$data[!u$data$obs %in% old$obs, ]
  fit <- lineage_fit(old, u$date)
  expect_error(lineage_update(fit, old, u$date), "already in `fit`")
  early_date <- u$date
  early_date[unique(new$obs)[1]] <- u$t0 + 3
  expect_error(lineage_update(fit, new, early_date), "refit with all the data")
  base <- lineage_baseline(old, u$date, method = "rcrp")
  expect_error(lineage_update(base, new, u$date), "no state")
  stale <- fit
  stale$state <- NULL
  expect_error(lineage_update(stale, new, u$date), "no state")
})

test_that("predict() scores new observations as the update's held-out 'ahead' scores", {
  u <- update_data(seed = 9)
  old <- u$data[u$data$obs %in% names(u$date)[u$date < u$t0 + 42], ]
  new <- u$data[!u$data$obs %in% old$obs, ]
  first <- unique(new$obs[u$date[new$obs] < u$t0 + 49])
  held <- stats::setNames(rep(TRUE, length(first)), first)
  # (With carry_items = "asked" the two differ by design: the fit asks only its
  # fitted observations' items, predict() those of the observations it is
  # given.)
  for (case in list(
    list(),
    list(flux_dates = u$t0 + 42),
    list(alpha = 0.5, carry = 100),
    list(dormant_half_life = 7)
  )) {
    fit <- do.call(
      lineage_fit,
      c(list(old, u$date, u$label, u$item_weights, u$part_weights), case)
    )
    pr <- predict(fit, new[new$obs %in% first, ], u$date)
    up <- lineage_update(
      fit,
      new[new$obs %in% first, ],
      u$date,
      u$label,
      holdout = held
    )
    expect_equal(
      pr$log_pred,
      up$heldout$ahead[match(pr$obs, up$heldout$obs)],
      tolerance = 1e-10
    )
    expect_true(all(
      abs(rowSums(predict(fit, new, u$date, type = "prob")) - 1) < 1e-12
    ))
  }
  pr <- predict(fit, new, u$date, label = u$label)
  expect_true(all(pr$prob >= pr$new | is.na(pr$lineage)))
  expect_error(predict(fit, old, u$date), "on or after")
  for (other in list(list(carry_items = "asked"), list(smoothing = "all"))) {
    f <- do.call(lineage_fit, c(list(old, u$date, u$label), other))
    expect_true(all(
      abs(rowSums(predict(f, new, u$date, type = "prob")) - 1) < 1e-12
    ))
  }
})

test_that("predict() refuses labels it would score with the wrong prior", {
  u <- update_data(seed = 9)
  old <- u$data[u$data$obs %in% names(u$date)[u$date < u$t0 + 42], ]
  new <- u$data[!u$data$obs %in% old$obs, ]
  ids <- unique(old$obs)
  acc <- lineage_fit(old, u$date, u$label, label_accuracy = 0.8)
  expect_error(predict(acc, new, u$date, label = u$label), "label_accuracy")
  # Without labels it places them by their items.
  expect_s3_class(predict(acc, new, u$date), "data.frame")
  bags <- stats::setNames(as.list(u$label[ids]), ids)
  bagged <- lineage_fit(old, u$date, bags)
  expect_error(
    predict(bagged, new, u$date, label = u$label),
    "several labels"
  )
  plain <- lineage_fit(old, u$date, u$label)
  expect_error(
    predict(plain, new, u$date, label = as.list(u$label)),
    "several labels"
  )
})

test_that("on the paper's golden data, every cut gives the full fit's merges, splits and flux slices", {
  skip_if_not_installed("jsonlite")
  cases <- list(
    "merge-off" = list(merge = TRUE, merge_names = NULL),
    "split-gibbs" = list(split_merge = 20, split_guard = NULL, seed = 3),
    "flux" = list(flux_detect = 0.2)
  )
  for (id in names(cases)) {
    g <- read_golden(id)
    ids <- unique(g$data$obs)
    d <- stats::setNames(as.Date(g$date), ids)
    u <- list(
      data = g$data,
      date = d,
      label = stats::setNames(g$name, ids),
      item_weights = g$item_weights,
      part_weights = g$part_weights,
      t0 = min(d)
    )
    pending <- 0
    for (cut in seq_len(floor(as.numeric(max(d) - min(d)) / 7))) {
      r <- do.call(update_vs_full, c(list(u, cuts = cut), cases[[id]]))
      expect_same_fit(r$full, r$update)
      # A merge due right after the cut's last slice is taken when the earlier
      # fit ends (pending).
      early <- u$data[u$data$obs %in% names(u$date)[u$date < u$t0 + 7 * cut], ]
      fit <- do.call(
        lineage_fit,
        c(
          list(
            early,
            u$date,
            label = u$label,
            item_weights = u$item_weights,
            part_weights = u$part_weights
          ),
          cases[[id]]
        )
      )
      pending <- pending + NROW(fit$state$pending_merges)
    }
    if (id == "merge-off") {
      expect_gt(nrow(r$full$merges), 0)
      expect_gt(pending, 0)
    }
    if (id == "split-gibbs") expect_gt(nrow(r$full$splits), 0)
  }
})

test_that("label accuracy updates the same when the first slices have fewer than two names", {
  u <- update_data(seed = 14)
  first <- names(u$date)[u$date < u$t0 + 14]
  keep <- u$label[first] == u$label[first][!is.na(u$label[first])][1]
  u$label[first][!keep | is.na(keep)] <- NA
  for (case in list(
    list(label_accuracy = 0.8),
    list(label_accuracy = 0.8, split_merge = 4),
    list(label_accuracy = c(0.8, `Amber Alpha` = 0.6), label_strength = 3)
  )) {
    for (cuts in list(1, 2, c(1, 2, 5))) {
      r <- do.call(update_vs_full, c(list(u, cuts = cuts, min_label = 1), case))
      expect_same_fit(r$full, r$update)
    }
  }
})
