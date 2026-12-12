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

test_that("flux_run: a sticky switch on daily slices, smoothed by a backward pass", {
  sim <- simulate_lineages(weeks = 12, flux_week = 6, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights, slice_days = 1,
                                 carry = 500, flux_carry = 125, flux_detect = 0.05, seed = 1, ...)
  a <- f()
  expect_null(a$slices$flux_p_smooth)
  s <- f(flux_run = 5)$slices
  expect_true(all(s$flux_p_smooth[-1] >= 0 & s$flux_p_smooth[-1] <= 1))
  expect_true(is.na(s$flux_p_smooth[1]))
  # Smoothed runs are no more broken up than the independent switches' days.
  runs <- function(x) sum(rle(x)$values)
  expect_lte(runs(s$flux_p_smooth[-1] >= 0.5), max(1, runs(a$slices$flux_p[-1] >= 0.5)))
  expect_error(f(flux_run = 1), "flux_run")
  expect_error(lineage_fit(sim$data, sim$info$date, flux_run = 5), "flux_detect")
})

test_that("flux_smooth matches brute-force enumeration", {
  ev <- c(NA, 1.2, -0.5, NA, 2, -3); lo <- c(0, 0.3, 0, 0, -0.2, 0); pi <- 0.1; run <- 3
  stay <- 1 - 1 / run; on <- pi / (1 - pi) / run
  paths <- as.matrix(expand.grid(rep(list(0:1), 5)))
  e <- ifelse(is.na(ev), 0, ev) + lo
  w <- apply(paths, 1, function(p) {
    pr <- c(1 - pi, pi)[p[1] + 1]
    for (j in 2:5) pr <- pr * (if (p[j - 1] == 1) c(1 - stay, stay) else c(1 - on, on))[p[j] + 1]
    pr * exp(sum(p * e[2:6]))
  })
  brute <- colSums(paths * w) / sum(w)
  expect_equal(lineagedp:::flux_smooth(ev, lo, pi, run)[-1], unname(brute))
})
