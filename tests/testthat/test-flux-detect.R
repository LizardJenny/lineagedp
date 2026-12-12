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

test_that("flux_prior and flux_temper: defaults change nothing, a flat per-slice prior matches the flat prior", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, ...)
  a <- f(); b <- f(flux_temper = 1, flux_prior = NULL)
  expect_identical(a$obs, b$obs)
  expect_identical(a$slices, b$slices)
  expect_true(all(is.finite(a$slices$flux_lbf[-1])))
  starts <- as.character(a$slices$from)
  flat <- f(flux_prior = setNames(rep(0.02, length(starts)), starts))
  expect_identical(a$slices$flux, flat$slices$flux)
  # A prior near 1 on every slice and a tiny temper turn the switch on nearly everywhere.
  hi <- f(flux_prior = setNames(rep(0.99, length(starts)), starts), flux_temper = 1e-6)
  expect_gte(mean(hi$slices$flux[-1]), 0.8)
  expect_error(f(flux_temper = 0), "flux_temper")
  expect_error(f(flux_prior = c("2001-01-01" = 0.5)), "starts no slice")
  expect_error(f(flux_prior = setNames(1, starts[2])), "flux_prior")
  expect_error(lineage_fit(sim$data, sim$info$date, flux_prior = setNames(0.5, starts[2])), "flux_detect")
})
