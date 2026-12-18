# Deaths: a lineage is dormant until the sampler closes it for good
# (fit$closed), and dies in that slice.

events_panel <- function(weeks = 30, stop_at = 8, seed = 1) {
  set.seed(seed)
  V <- 200
  prof <- function(s) {
    p <- numeric(V)
    p[s] <- stats::rgamma(length(s), 1.5)
    p / sum(p)
  }
  P <- lapply(list(1:25, 101:125), prof)
  rows <- list()
  info <- list()
  id <- 0
  for (t in seq_len(weeks)) {
    # Deck 1 stops after week `stop_at`; deck 2 runs throughout.
    for (k in if (t <= stop_at) 1:2 else 2) {
      for (j in 1:15) {
        id <- id + 1
        x <- stats::rmultinom(1, 30, 0.95 * P[[k]] + 0.05 / V)[, 1]
        nz <- which(x > 0)
        o <- sprintf("o%05d", id)
        rows[[id]] <- data.frame(
          obs = o,
          item = sprintf("i%03d", nz),
          count = x[nz]
        )
        info[[id]] <- data.frame(obs = o, week = t, deck = k)
      }
    }
  }
  info <- do.call(rbind, info)
  list(
    data = do.call(rbind, rows),
    date = stats::setNames(
      as.Date("2020-01-06") + 7 * (info$week - 1),
      info$obs
    ),
    info = info
  )
}

test_that("a lineage dies when the sampler closes it, not when last seen", {
  d <- events_panel()
  fit <- lineage_fit(d$data, d$date)
  expect_s3_class(fit$closed, "data.frame")
  expect_named(fit$closed, c("slice", "lineage", "reason"))
  deck1 <- as.integer(names(which.max(table(
    fit$obs$lineage[d$info$deck == 1]
  ))))
  ev <- lineage_events(fit)
  death <- ev[ev$event == "death" & ev$lineage == deck1, ]
  expect_equal(nrow(death), 1)
  expect_equal(death$last_seen, 8L)
  expect_equal(death$slice, fit$closed$slice[fit$closed$lineage == deck1])
  expect_gt(death$slice, death$last_seen)
  expect_equal(fit$closed$reason[fit$closed$lineage == deck1], "faded")
  # Deck 2 is still open at the end: no death.
  deck2 <- as.integer(names(which.max(table(
    fit$obs$lineage[d$info$deck == 2]
  ))))
  expect_false(any(ev$event == "death" & ev$lineage == deck2))
})

test_that("a lineage pooled at the end has no death; one that expires does", {
  d <- events_panel()
  deck1_of <- function(fit) {
    as.integer(names(which.max(table(fit$obs$lineage[d$info$deck == 1]))))
  }
  kept <- lineage_fit(d$data, d$date, revive = 1, revive_max_days = 1000)
  ev <- lineage_events(kept)
  expect_false(any(ev$event == "death" & ev$lineage == deck1_of(kept)))
  expect_equal(sum(kept$state$sampler$pooled), 1)

  gone <- lineage_fit(d$data, d$date, revive = 1, revive_max_days = 100)
  cl <- gone$closed[gone$closed$lineage == deck1_of(gone), ]
  expect_equal(cl$reason, "expired")
  # Away more than 100 days (15 weekly slices) after its last slice, 8.
  expect_equal(cl$slice, 8L + 15L)
  ev <- lineage_events(gone)
  dead <- ev$event == "death" & ev$lineage == deck1_of(gone)
  expect_equal(ev$slice[dead], cl$slice)
})

test_that("without the closures, a death is the last slice seen, as before", {
  d <- events_panel()
  fit <- lineage_fit(d$data, d$date)
  fit$closed <- NULL
  ev <- lineage_events(fit)
  death <- ev[ev$event == "death", ]
  expect_equal(death$slice, death$last_seen)
  expect_true(all(death$slice < nrow(fit$slices)))
})

test_that("updates join the closures; static and weekly baselines have none", {
  d <- events_panel()
  early <- d$info$obs[d$info$week <= 15]
  late <- d$info$obs[d$info$week > 15]
  one <- lineage_fit(d$data, d$date)
  first <- lineage_fit(d$data[d$data$obs %in% early, ], d$date[early])
  both <- lineage_update(first, d$data[d$data$obs %in% late, ], d$date[late])
  expect_equal(both$closed, one$closed)
  old <- first
  old$closed <- NULL
  expect_null(
    lineage_update(old, d$data[d$data$obs %in% late, ], d$date[late])$closed
  )
  expect_s3_class(lineage_baseline(d$data, d$date)$closed, "data.frame")
  expect_null(lineage_baseline(d$data, d$date, method = "static")$closed)
})

test_that("the timeline and flow mark a death at the lineage's last slice", {
  d <- events_panel()
  fit <- lineage_fit(d$data, d$date)
  ev <- lineage_events(fit)
  dead <- ev[ev$event == "death", ]
  expect_gt(nrow(dead), 0)
  tl <- timeline_table(fit, NULL, top = 100, min_n = 5)$events
  tl <- tl[tl$event == "death", ]
  expect_equal(tl$slice, dead$last_seen[match(tl$lineage, dead$lineage)])
  expect_equal(tl$date, fit$slices$from[tl$slice])
  fl <- flow_table(fit, NULL, top = 100, min_n = 5)$marks
  fl <- fl[fl$event == "death", ]
  expect_equal(fl$slice, dead$last_seen[match(fl$lineage, dead$lineage)] + 1L)
})
