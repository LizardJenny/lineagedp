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

test_that("flux_in_play scores the switch on the cards in play and leaves the default alone", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, ...)
  a <- f(); b <- f(flux_in_play = NULL)
  expect_identical(a$obs, b$obs)
  expect_null(a$slices$in_play)
  p0 <- f(flux_in_play = 0)
  s <- p0$slices
  expect_equal(p0$params$flux_in_play, 0)
  expect_true(all(is.na(s$in_play[1])))
  expect_true(all(s$in_play[-1] > 0, na.rm = TRUE))
  fw <- which(s$from <= sim$flux_date & s$from + 6 >= sim$flux_date)
  expect_true(any(s$flux[fw + 0:2]))
  # A floor no carried weight reaches leaves only the slice's own cards in play.
  hi <- f(flux_in_play = 1e9)
  week_cards <- vapply(seq_len(nrow(hi$slices)), function(t) {
    o <- hi$obs$obs[hi$obs$slice == t & !is.na(hi$obs$lineage)]
    d <- sim$data[sim$data$obs %in% o, ]
    length(unique(paste(d$part, d$item)))
  }, 1)
  expect_equal(hi$slices$in_play[-1], week_cards[-1])
  expect_true(all(s$in_play[-1] >= hi$slices$in_play[-1]))
  expect_error(f(flux_in_play = -1), "flux_in_play")
})

test_that("flux_vocab pads the switch's vocabulary and leaves the default alone", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, ...)
  V <- length(unique(paste(sim$data$part, sim$data$item)))
  a <- f()
  # The fit's own count is the default: bit for bit the same fit.
  b <- f(flux_vocab = V)
  expect_identical(a$obs, b$obs)
  expect_identical(a$slices$flux_lbf, b$slices$flux_lbf)
  expect_equal(b$params$flux_vocab, V)
  # More never-played tokens put more prior mass on the switch: every slice's evidence moves.
  big <- f(flux_vocab = 10 * V)
  expect_false(isTRUE(all.equal(a$slices$flux_lbf[-1], big$slices$flux_lbf[-1])))
  expect_error(f(flux_vocab = V - 1), "flux_vocab")
  expect_error(f(flux_vocab = 0), "flux_vocab")
  expect_error(f(flux_vocab = 2 * V, flux_in_play = 1), "flux_vocab")
})

test_that("flux_vocab combines with flux_prior and flux_temper", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, ...)
  V <- length(unique(paste(sim$data$part, sim$data$item)))
  starts <- as.character(f()$slices$from)
  pr <- setNames(rep(0.3, length(starts)), starts)
  a <- f(flux_prior = pr, flux_temper = 0.5)
  b <- f(flux_prior = pr, flux_temper = 0.5, flux_vocab = V)
  expect_identical(a$obs, b$obs)
  expect_identical(a$slices$flux_lbf, b$slices$flux_lbf)
  big <- f(flux_prior = pr, flux_temper = 0.5, flux_vocab = 2 * V)
  expect_equal(big$params$flux_vocab, 2 * V)
  expect_equal(big$params$flux_temper, 0.5)
})
