sim <- simulate_lineages(weeks = 3, obs_per_week = 15, seed = 4)
d <- sim$data
dt <- sim$info$date
fit2 <- function(...) lineage_fit(..., sweeps = 2)

test_that("data must be a data frame", {
  expect_error(fit2(as.matrix(d), date = dt), "`data` must be a data frame")
})

test_that("an infinite count is an error", {
  d2 <- d
  d2$count[1] <- Inf
  expect_error(fit2(d2, date = dt), "`count` must be finite")
})

test_that("data where every row has weight 0 is an error", {
  items <- unique(as.character(d$item))
  expect_error(
    fit2(d, date = dt, item_weights = setNames(rep(0, length(items)), items)),
    "weight 0"
  )
})

test_that("weights named for items or parts not in the data warn", {
  expect_warning(
    fit2(d, date = dt, item_weights = c(not_an_item = 0.3)),
    "none of the items named in `item_weights` is in `data`: \"not_an_item\""
  )
  # A list of items longer than the data, like every land in the game, is fine.
  expect_no_warning(fit2(
    d,
    date = dt,
    item_weights = c(setNames(0.3, d$item[1]), not_an_item = 0.3)
  ))
  d2 <- d
  d2$part <- ifelse(seq_len(nrow(d2)) %% 4 == 0, "side", "main")
  expect_warning(
    fit2(d2, date = dt, part_weights = c(sideboard = 0.55, other = 2)),
    "`part_weights` names 2 parts not in `data`"
  )
  expect_no_warning(fit2(d2, date = dt, part_weights = c(side = 0.55)))
})

test_that("the unknown-weights warning comes once, however many restarts", {
  w <- 0
  withCallingHandlers(
    fit2(d, date = dt, item_weights = c(nope = 0.3), restarts = 2),
    warning = function(cnd) {
      w <<- w + 1
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(w, 1)
})

test_that("sweeps must be a finite whole number", {
  sim <- simulate_lineages(weeks = 3, obs_per_week = 10, seed = 1)
  expect_error(lineage_fit(sim$data, sim$info$date, sweeps = Inf), "sweeps")
  expect_error(lineage_fit(sim$data, sim$info$date, sweeps = 2.5), "sweeps")
})

test_that("restarts whose seeds the generator can't take stop before any run", {
  sim <- simulate_lineages(weeks = 3, obs_per_week = 10, seed = 1)
  expect_error(
    lineage_fit(sim$data, sim$info$date, seed = 2^31 - 10, restarts = 2),
    "below 2\\^31"
  )
  expect_error(
    lineage_fit(
      sim$data,
      sim$info$date,
      seed = 2^32 - 10,
      restarts = 2,
      rng = "mulberry32"
    ),
    "below 2\\^32"
  )
})

test_that("a flux date marks the slice that holds it, with a fractional slice_days too", {
  sim <- simulate_lineages(weeks = 6, obs_per_week = 10, seed = 1)
  t0 <- min(as.Date(sim$info$date))
  # slices of 3.5 days start at t0, t0 + 3.5, t0 + 7, ...; t0 + 10 is in the
  # slice starting at t0 + 7
  fit <- lineage_fit(
    sim$data,
    sim$info$date,
    slice_days = 3.5,
    flux_dates = t0 + 10,
    flux_days = 0.5
  )
  expect_equal(which(fit$slices$flux), 3L)
})
