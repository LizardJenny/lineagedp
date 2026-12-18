# tune_compare(): every method tuned the same way.

sim_c <- simulate_lineages(
  weeks = 8,
  obs_per_week = 25,
  births = 5,
  offshoots = NULL,
  seed = 2
)

test_that("every method gets the same budget, seeds, held-out observations and criteria", {
  cmp <- tune_compare(
    sim_c$data,
    sim_c$info$date,
    methods = c("fit", "rcrp"),
    n = 3,
    truth = sim_c$info$lineage
  )
  expect_s3_class(cmp, "lineage_tune_compare")
  expect_identical(names(cmp$tunes), c("fit", "rcrp"))
  expect_identical(cmp$best$method, c("fit", "rcrp"))
  expect_identical(names(cmp$criteria), c("heldout", "stability", "labels"))
  # Both forecast, so held-out is scored ahead.
  expect_identical(cmp$heldout_type, "ahead")
  # The same number of draws for each, besides configuration 0.
  expect_equal(nrow(cmp$tunes$fit$results), 4)
  expect_equal(nrow(cmp$tunes$rcrp$results), 4)
  # Each run is lineage_tune() with the same arguments.
  alone <- lineage_tune(
    sim_c$data,
    sim_c$info$date,
    model = "baseline",
    method = "rcrp",
    n = 3,
    criteria = c("heldout", "stability", "labels"),
    truth = sim_c$info$lineage
  )
  keep <- setdiff(names(alone$results), "seconds")
  expect_identical(cmp$tunes$rcrp$results[, keep], alone$results[, keep])
  # carry and dormant_half_life belong to lineage_fit() only.
  expect_identical(cmp$dropped$rcrp, character(0))
  expect_false("dormant_half_life" %in% names(cmp$tunes$fit$space))
  expect_false("dormant_half_life" %in% names(cmp$tunes$rcrp$space))

  # Paired against the reference, seed by seed.
  p <- cmp$paired
  expect_true(all(p$method == "rcrp"))
  expect_equal(nrow(p), 3 * 2)
  expect_equal(p$difference, p$value - p$reference_value)
  # The pooled results rank every configuration of every method.
  expect_equal(nrow(cmp$results), 8)
  expect_true(any(cmp$results$pareto))
  expect_output(print(cmp), "minus that of fit")
})

test_that("a static or weekly baseline makes every method score held-out within", {
  cmp <- tune_compare(
    sim_c$data,
    sim_c$info$date,
    methods = c("fit", "static"),
    n = 2,
    carry = 300,
    dormant_half_life = 14
  )
  expect_identical(cmp$heldout_type, "within")
  expect_identical(cmp$dropped$static, c("carry", "dormant_half_life"))
  expect_true("dormant_half_life" %in% names(cmp$tunes$fit$space))
  expect_equal(cmp$current$config, c(0, 0))
  expect_error(
    tune_compare(
      sim_c$data,
      sim_c$info$date,
      methods = c("fit", "weekly"),
      heldout_type = "ahead",
      n = 2
    ),
    "forecast"
  )
})

test_that("spaces and args are per method, and bad input is refused", {
  cmp <- tune_compare(
    sim_c$data,
    sim_c$info$date,
    methods = c("fit", "rcrp"),
    spaces = list(
      fit = data.frame(carry = c(200, 800)),
      rcrp = list(alpha = c(1, 10))
    ),
    args = list(rcrp = list(beta = 0.05)),
    search = "grid",
    reference = "rcrp"
  )
  expect_equal(cmp$tunes$fit$results$carry, c(500, 200, 800))
  expect_equal(cmp$tunes$rcrp$results$alpha, c(3, 1, 10))
  expect_equal(cmp$tunes$rcrp$fixed$beta, 0.05)
  expect_true(all(cmp$paired$method == "fit"))
  expect_error(
    tune_compare(sim_c$data, sim_c$info$date, methods = "fit"),
    "two or more"
  )
  expect_error(
    tune_compare(sim_c$data, sim_c$info$date, methods = c("fit", "nope")),
    "two or more"
  )
  expect_error(
    tune_compare(
      sim_c$data,
      sim_c$info$date,
      methods = c("fit", "rcrp"),
      reference = "static"
    ),
    "reference"
  )
  expect_error(
    tune_compare(
      sim_c$data,
      sim_c$info$date,
      methods = c("fit", "rcrp"),
      spaces = list(weekly = list(alpha = 1))
    ),
    "named by methods"
  )
})

test_that("revive goes to the fit and the RCRP baseline, not to static or weekly", {
  cmp <- tune_compare(
    sim_c$data,
    sim_c$info$date,
    methods = c("fit", "rcrp", "static"),
    n = 1,
    revive = 1
  )
  expect_identical(names(cmp$tunes), c("fit", "rcrp", "static"))
  expect_true(all(c("revive", "revive_days") %in% names(cmp$tunes$fit$space)))
  expect_true(all(c("revive", "revive_days") %in% names(cmp$tunes$rcrp$space)))
  expect_false("revive" %in% names(cmp$tunes$static$space))
  expect_true("revive" %in% cmp$dropped$static)
  expect_false("revive" %in% cmp$dropped$rcrp)
  # The other revival settings are dropped for static and weekly too.
  cmp <- tune_compare(
    sim_c$data,
    sim_c$info$date,
    methods = c("rcrp", "static"),
    n = 1,
    revive = 1,
    revive_days = 60,
    revive_max_days = 300,
    revive_min_obs = 3,
    revive_label_weight = 0
  )
  expect_true(all(revival_settings %in% cmp$dropped$static))
  expect_false(any(revival_settings %in% cmp$dropped$rcrp))
})
