# revive: a quiet lineage with revive_min_obs or more observations goes into a
# revival pool instead of being closed, and can come back after a long break
# until it has been away revive_max_days.

# A panel of three decks. Deck 1 is away for `gap` weeks, long enough for a fit
# without revival to close it, and comes back with the same items. With
# `impostor`, a different deck (items 26 to 50) turns up after the break under
# deck 1's name.
revival_panel <- function(gap = 20, weeks = 30, per = 20, impostor = FALSE,
                          seed = 1) {
  set.seed(seed)
  V <- 300
  prof <- function(s) {
    p <- numeric(V)
    p[s] <- stats::rgamma(length(s), 1.5)
    p / sum(p)
  }
  P <- lapply(list(1:25, 101:125, 201:225, 26:50), prof)
  silent <- 5 + seq_len(gap)
  rows <- list()
  info <- list()
  id <- 0
  for (t in seq_len(weeks)) {
    who <- rep(1:3, each = per)
    if (t %in% silent) who <- who[who != 1]
    if (impostor && t > max(silent)) who <- c(who[who != 1], rep(4, per))
    for (k in who) {
      id <- id + 1
      x <- stats::rmultinom(1, 30, 0.95 * P[[k]] + 0.05 / V)[, 1]
      nz <- which(x > 0)
      o <- sprintf("o%05d", id)
      rows[[id]] <- data.frame(
        obs = o,
        item = sprintf("i%03d", nz),
        count = x[nz]
      )
      name <- c("Deck A", "Deck B", "Deck C", "Deck A")[k]
      info[[id]] <- data.frame(obs = o, week = t, truth = k, name = name)
    }
  }
  info <- do.call(rbind, info)
  list(
    data = do.call(rbind, rows),
    date = stats::setNames(
      as.Date("2030-01-07") + 7 * (info$week - 1),
      info$obs
    ),
    label = stats::setNames(info$name, info$obs),
    info = info,
    silent = silent
  )
}

# The lineage of deck `k`'s observations before and after the break.
before_after <- function(fit, d, k = 1) {
  lin <- fit$obs$lineage[match(d$info$obs, fit$obs$obs)]
  mine <- d$info$truth == k
  list(
    before = unique(lin[mine & d$info$week < min(d$silent)]),
    after = unique(lin[mine & d$info$week > max(d$silent)])
  )
}

test_that("revive = 0 is the default and fits as before", {
  d <- revival_panel(weeks = 12, gap = 3)
  a <- lineage_fit(d$data, d$date, d$label)
  b <- lineage_fit(d$data, d$date, d$label, revive = 0, revive_days = 30)
  expect_identical(a$obs, b$obs)
  expect_identical(a$slices, b$slices)
  expect_identical(a$state$sampler, b$state$sampler)
  expect_identical(a$params$revive, 0)
  expect_null(a$state$sampler$pooled)
})

test_that("without revival a long break opens a new lineage; with it the deck comes back", {
  d <- revival_panel()
  off <- before_after(lineage_fit(d$data, d$date), d)
  expect_length(off$before, 1)
  expect_false(any(off$after %in% off$before))
  fit <- lineage_fit(d$data, d$date, revive = 1)
  on <- before_after(fit, d)
  expect_identical(on$after, on$before)
  # The other decks are fitted as one lineage each, as without revival.
  for (k in 2:3) {
    lin <- fit$obs$lineage[match(d$info$obs[d$info$truth == k], fit$obs$obs)]
    expect_length(unique(lin), 1)
  }
})

test_that("a new deck under a pooled lineage's name stays new", {
  d <- revival_panel(impostor = TRUE)
  # With no label memory (revive_label_weight = 0), and with the default share
  # of it: the name helps, but the items decide.
  for (w in c(0, 0.5)) {
    fit <- lineage_fit(
      d$data,
      d$date,
      d$label,
      revive = 1,
      label_weight = 1,
      revive_label_weight = w
    )
    lin <- fit$obs$lineage[match(d$info$obs, fit$obs$obs)]
    deck_a <- unique(lin[d$info$truth == 1 & d$info$week < min(d$silent)])
    impostor <- unique(lin[d$info$truth == 4])
    expect_length(impostor, 1)
    expect_false(impostor %in% deck_a)
  }
})

test_that("a pooled lineage keeps revive_label_weight of its label memory", {
  d <- revival_panel()
  early <- d$data[d$data$obs %in% d$info$obs[d$info$week <= 20], ]
  memory <- function(w) {
    st <- lineage_fit(
      early,
      d$date,
      d$label,
      revive = 1,
      revive_label_weight = w
    )$state$sampler
    expect_true(any(st$pooled == 1))
    st$carry_lab_total[st$pooled == 1]
  }
  none <- memory(0)
  half <- memory(0.5)
  all <- memory(1)
  expect_true(all(none == 0))
  expect_true(all(half > 0))
  expect_equal(half, all / 2)
})

test_that("a pooled lineage keeps its faded carry", {
  d <- revival_panel()
  early <- d$data[d$data$obs %in% d$info$obs[d$info$week <= 20], ]
  st <- lineage_fit(early, d$date, revive = 1)$state$sampler
  pooled <- st$pooled == 1
  expect_true(any(pooled))
  # Frozen where dormant_half_life (14 days) had faded it, not back at 1.
  expect_true(all(st$fade[pooled] > 0 & st$fade[pooled] < 1))
  s <- -log2(st$fade[pooled]) * 14 / 7
  expect_equal(s, round(s))
  # Without dormant fading there is nothing to keep.
  st <- lineage_fit(
    early,
    d$date,
    revive = 1,
    dormant_half_life = Inf
  )$state$sampler
  expect_true(all(st$fade == 1))
})

test_that("a pooled lineage away more than revive_max_days is closed", {
  d <- revival_panel()
  # The deck is away 20 weeks: kept with a long enough limit (and with none),
  # closed with a short one, so it comes back as a new lineage.
  for (max_days in c(200, Inf)) {
    on <- before_after(
      lineage_fit(d$data, d$date, revive = 1, revive_max_days = max_days),
      d
    )
    expect_identical(on$after, on$before)
  }
  off <- before_after(
    lineage_fit(d$data, d$date, revive = 1, revive_max_days = 70),
    d
  )
  expect_false(any(off$after %in% off$before))
  # The pool shrinks: by week 20 the deck has been away 15 weeks.
  early <- d$data[d$data$obs %in% d$info$obs[d$info$week <= 20], ]
  kept <- lineage_fit(early, d$date, revive = 1)$state$sampler
  short <- lineage_fit(
    early,
    d$date,
    revive = 1,
    revive_max_days = 70
  )$state$sampler
  expect_lt(sum(short$pooled), sum(kept$pooled))
})

test_that("revive_min_obs counts observations, not their weights", {
  d <- revival_panel()
  early <- d$data[d$data$obs %in% d$info$obs[d$info$week <= 20], ]
  # Deck 1 (100 observations before its break) weighs a tenth of the others,
  # so its weighted count is about 14: pooled at revive_min_obs = 50 on its
  # count all the same.
  ids <- unique(early$obs)
  deck <- d$info$truth[match(ids, d$info$obs)]
  w <- stats::setNames(ifelse(deck == 1, 0.1, 1), ids)
  st <- lineage_fit(
    early,
    d$date,
    obs_weights = w,
    revive = 1,
    revive_min_obs = 50
  )$state$sampler
  expect_equal(st$n_obs, round(st$n_obs))
  pooled <- st$pooled == 1
  expect_equal(sum(pooled), 1)
  expect_equal(st$n_obs[pooled], 100)
  expect_lt(st$n_seen[pooled], 50)
  # The deck has 100 observations before its break: pooled at 5, not at 200.
  never <- lineage_fit(early, d$date, revive = 1, revive_min_obs = 200)
  expect_false(any(never$state$sampler$pooled == 1))
  off <- before_after(
    lineage_fit(d$data, d$date, revive = 1, revive_min_obs = 200),
    d
  )
  expect_false(any(off$after %in% off$before))
})

test_that("a merge passes the merged lineage's counts to the one it joins", {
  # One deck under two names: the label-guided start opens a lineage per name,
  # and the merge step joins them. Every observation then belongs to the
  # survivor, and so do their counts for revival.
  set.seed(1)
  items <- sprintf("i%02d", 1:40)
  p <- stats::rgamma(40, 1)
  rows <- list()
  info <- list()
  for (t in 0:5) {
    for (j in 1:20) {
      o <- sprintf("o%03d", 20 * t + j)
      x <- table(sample(items, 30, TRUE, p))
      rows[[o]] <- data.frame(obs = o, item = names(x), count = as.numeric(x))
      info[[o]] <- data.frame(
        obs = o,
        date = as.Date("2020-01-06") + 7 * t,
        name = if (j <= 10) "a" else "b"
      )
    }
  }
  d <- do.call(rbind, rows)
  info <- do.call(rbind, info)
  fit <- lineage_fit(
    d,
    stats::setNames(info$date, info$obs),
    label = stats::setNames(info$name, info$obs),
    min_label = 1,
    label_weight = 5,
    merge = TRUE,
    merge_names = NULL,
    revive = 1
  )
  expect_gte(nrow(fit$merges), 1)
  st <- fit$state$sampler
  lin <- match(st$open, fit$state$first_seen)
  n <- as.numeric(table(factor(fit$obs$lineage, levels = lin)))
  expect_equal(st$n_obs, n)
  expect_equal(st$n_seen, n)
})

test_that("revival works with the label-accuracy prior", {
  # A pooled lineage is still scored, so its accuracy cache must be complete
  # (this crashed before 16 Dec 2026).
  d <- revival_panel()
  fit <- lineage_fit(d$data, d$date, d$label, label_accuracy = 0.9, revive = 1)
  on <- before_after(fit, d)
  expect_identical(on$after, on$before)
})

test_that("lineage_update() continues a fit with revival exactly", {
  d <- revival_panel()
  whole <- lineage_fit(d$data, d$date, d$label, revive = 1, revive_days = 60)
  early_ids <- d$info$obs[d$info$week <= 20]
  early <- d$data[d$data$obs %in% early_ids, ]
  late <- d$data[!d$data$obs %in% early_ids, ]
  first <- lineage_fit(early, d$date, d$label, revive = 1, revive_days = 60)
  expect_true(any(first$state$sampler$pooled == 1))
  continued <- lineage_update(first, late, d$date, d$label)
  expect_identical(continued$obs$lineage, whole$obs$lineage)
  expect_identical(continued$params$revive, 1)
  expect_error(
    predict(first, late, d$date),
    "does not cover fits with `revive`"
  )
})

test_that("lineage_update() continues an earlier form of revival, warning", {
  d <- revival_panel()
  early_ids <- d$info$obs[d$info$week <= 20]
  early <- d$data[d$data$obs %in% early_ids, ]
  late <- d$data[!d$data$obs %in% early_ids, ]
  old <- lineage_fit(early, d$date, d$label, revive = 1)
  for (a in c("revive_max_days", "revive_min_obs", "revive_label_weight")) {
    old$state$model_args[[a]] <- NULL
  }
  old$state$sampler$n_obs <- NULL
  old$state$sampler$fade <- NULL
  expect_warning(
    continued <- lineage_update(old, late, d$date, d$label),
    "earlier form of revival"
  )
  expect_identical(continued$params$revive_max_days, Inf)
  expect_identical(continued$params$revive_label_weight, 0)
})

test_that("the RCRP baseline takes revival; the other baselines refuse it", {
  d <- revival_panel(weeks = 12, gap = 3)
  a <- lineage_baseline(d$data, d$date, method = "rcrp")
  b <- lineage_baseline(d$data, d$date, method = "rcrp", revive = 0)
  expect_identical(a$obs, b$obs)
  expect_s3_class(
    lineage_baseline(d$data, d$date, method = "rcrp", revive = 1),
    "lineage_fit"
  )
  expect_error(
    lineage_baseline(d$data, d$date, method = "weekly", revive = 1),
    "rcrp"
  )
})

test_that("the revival settings are checked", {
  d <- revival_panel(weeks = 3, gap = 1)
  for (bad in list(-1, NA, Inf, c(1, 2), "1")) {
    expect_error(lineage_fit(d$data, d$date, revive = bad), "`revive`")
  }
  for (bad in list(0, -5, NA, Inf)) {
    expect_error(
      lineage_fit(d$data, d$date, revive = 1, revive_days = bad),
      "`revive_days`"
    )
  }
  for (bad in list(0, -5, NA, c(1, 2))) {
    expect_error(
      lineage_fit(d$data, d$date, revive = 1, revive_max_days = bad),
      "`revive_max_days`"
    )
  }
  for (bad in list(0, 2.5, NA, Inf)) {
    expect_error(
      lineage_fit(d$data, d$date, revive = 1, revive_min_obs = bad),
      "`revive_min_obs`"
    )
  }
  for (bad in list(-0.1, 1.5, NA)) {
    expect_error(
      lineage_fit(d$data, d$date, revive = 1, revive_label_weight = bad),
      "`revive_label_weight`"
    )
  }
  # The baselines check them too, before using them.
  for (method in c("rcrp", "weekly")) {
    expect_error(
      lineage_baseline(d$data, d$date, method = method, revive = NA),
      "`revive` must be"
    )
  }
})

test_that("tune_space() adds the declared revival ranges when asked", {
  off <- tune_space()
  expect_false(any(c("revive", "revive_days") %in% names(off)))
  on <- tune_space(revival = TRUE)
  expect_equal(unlist(on$revive[c("lower", "upper")]), c(lower = 0, upper = 3))
  expect_false(on$revive$log)
  expect_equal(
    unlist(on$revive_days[c("lower", "upper")]),
    c(lower = 14, upper = 364)
  )
  expect_true(on$revive_days$log)
  expect_equal(
    unlist(on$revive_max_days[c("lower", "upper")]),
    c(lower = 56, upper = 2912)
  )
  expect_true(on$revive_max_days$log)
  expect_equal(
    unlist(on$revive_min_obs[c("lower", "upper")]),
    c(lower = 2, upper = 20)
  )
  expect_true(on$revive_min_obs$integer)
  expect_equal(
    unlist(on$revive_label_weight[c("lower", "upper")]),
    c(lower = 0, upper = 1)
  )
  # revive_label_weight only with labels.
  expect_false(
    "revive_label_weight" %in% names(tune_space(labels = FALSE, revival = TRUE))
  )
  rcrp <- tune_space("baseline", method = "rcrp", revival = TRUE)
  expect_true(all(revival_settings %in% names(rcrp)))
  weekly <- tune_space("baseline", method = "weekly", revival = TRUE)
  expect_false("revive" %in% names(weekly))
})
