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

test_that("in_play_model: every card in play is the plain fit, and the switch is the model's exact conditional", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  hold <- stats::setNames(seq_len(nrow(sim$info)) %% 10 == 0, sim$info$obs)
  f <- function(...) lineage_fit(sim$data, sim$info$date, sim$info$label, part_weights = sim$part_weights,
                                 carry = 500, flux_carry = 125, flux_detect = 0.02, seed = 1, holdout = hold,
                                 split_merge = 2, merge = TRUE, ...)
  a <- f(); b <- f(in_play_model = "all")
  expect_identical(a$obs, b$obs)
  expect_identical(a$heldout, b$heldout)
  expect_identical(a$merges, b$merges)
  expect_identical(a$slices, b$slices[names(a$slices)])
  old <- options(lineagedp.check_switch = TRUE)
  on.exit(options(old))
  p <- f(in_play_model = TRUE)
  expect_lt(attr(p, "check")[["lbf"]], 1e-8)
  expect_lt(attr(p, "check")[["tot"]], 1e-10)
  expect_true(all(p$slices$in_play <= p$params$vocabulary))
  expect_true(all(is.finite(p$heldout$ahead)))
  expect_error(f(in_play_model = TRUE, flux_in_play = 1), "not both")
})
