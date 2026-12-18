# revive: a quiet lineage with 5 or more observations is never closed for
# good, and can come back on its items (not its name) after a long break.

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

test_that("a pooled lineage keeps no name: a new deck under its name stays new", {
  d <- revival_panel(impostor = TRUE)
  fit <- lineage_fit(d$data, d$date, d$label, revive = 1, label_weight = 1)
  lin <- fit$obs$lineage[match(d$info$obs, fit$obs$obs)]
  deck_a <- unique(lin[d$info$truth == 1 & d$info$week < min(d$silent)])
  impostor <- unique(lin[d$info$truth == 4])
  expect_length(impostor, 1)
  expect_false(impostor %in% deck_a)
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

test_that("revive and revive_days are checked", {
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
  rcrp <- tune_space("baseline", method = "rcrp", revival = TRUE)
  expect_true(all(c("revive", "revive_days") %in% names(rcrp)))
  weekly <- tune_space("baseline", method = "weekly", revival = TRUE)
  expect_false("revive" %in% names(weekly))
})
