test_that("flux_detect = 0 is the plain fit, and flux_detect cannot be combined with flux_dates", {
  sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 3)
  a <- lineage_fit(sim$data, sim$info$date, sim$info$label, seed = 2)
  b <- lineage_fit(sim$data, sim$info$date, sim$info$label, seed = 2, flux_detect = 0)
  expect_identical(a$obs, b$obs)
  expect_null(b$slices$flux_p)
  expect_error(lineage_fit(sim$data, sim$info$date, flux_dates = "2031-11-20", flux_detect = 0.1), "not both")
  expect_error(lineage_fit(sim$data, sim$info$date, flux_detect = 1), "flux_detect")
})

test_that("shock detection finds a planted flux week", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  fit <- lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                     carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1)
  s <- fit$slices
  fw <- which(s$from <= sim$flux_date & s$from + 6 >= sim$flux_date)
  expect_true(any(s$flux[fw + 0:2]))
  expect_false(s$flux[1])
  expect_true(all(s$flux_p >= 0 & s$flux_p <= 1, na.rm = TRUE))
  expect_lte(sum(s$flux[-(fw + 0:2)]), 3)
})

test_that("flux_vote_cap = Inf is the plain sum, and a cap changes only the switch's evidence", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, ...)
  a <- f(); b <- f(flux_vote_cap = Inf)
  expect_identical(a$obs, b$obs)
  expect_identical(a$slices, b$slices)
  cfit <- f(flux_vote_cap = 3)
  expect_equal(cfit$params$flux_vote_cap, 3)
  fw <- which(cfit$slices$from <= sim$flux_date & cfit$slices$from + 6 >= sim$flux_date)
  expect_true(any(cfit$slices$flux[fw + 0:2]))
  expect_error(f(flux_vote_cap = 0), "flux_vote_cap")
})

test_that("flux_vote_min = 0 is the drawn switch, and a one-sided vote sets the switch from the count", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, ...)
  a <- f(); b <- f(flux_vote_min = 0)
  expect_identical(a$obs, b$obs)
  expect_identical(a$slices, b$slices)
  v <- f(flux_vote_min = 2)
  s <- v$slices
  expect_equal(v$params$flux_vote_min, 2)
  expect_true(is.na(s$flux_votes[1]))
  expect_identical(s$flux[-1], s$flux_votes[-1] >= 2)
  expect_true(all(s$flux_p >= 0 & s$flux_p <= 1, na.rm = TRUE))
  expect_true(all(s$flux_votes_small <= s$flux_votes, na.rm = TRUE))
  fw <- which(s$from <= sim$flux_date & s$from + 6 >= sim$flux_date)
  expect_true(any(s$flux[fw + 0:2]))
  expect_error(f(flux_vote_min = 1.5), "flux_vote_min")
  expect_error(lineage_fit(sim$data, sim$info$date, flux_vote_min = 2), "needs")
})

test_that("flux_vote_lists = 1 counts every lineage, and a higher bar drops small lineages' votes", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, flux_vote_min = 2, ...)
  a <- f(); b <- f(flux_vote_lists = 1)
  expect_identical(a$slices, b$slices)
  v <- f(flux_vote_lists = 5)$slices
  expect_true(all(v$flux_votes_small == 0, na.rm = TRUE))
  expect_identical(v$flux[-1], v$flux_votes[-1] >= 2)
  expect_error(f(flux_vote_lists = 0), "flux_vote_lists")
})
