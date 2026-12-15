test_that("flux_detect = 0 is the plain fit, and flux_detect cannot be combined with flux_dates", {
  sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 3)
  a <- lineage_fit(sim$data, sim$info$date, sim$info$label, seed = 2)
  b <- lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    seed = 2,
    flux_detect = 0
  )
  expect_identical(a$obs, b$obs)
  expect_null(b$slices$flux_p)
  expect_error(
    lineage_fit(
      sim$data,
      sim$info$date,
      flux_dates = "2031-11-20",
      flux_detect = 0.1
    ),
    "not both"
  )
  expect_error(
    lineage_fit(sim$data, sim$info$date, flux_detect = 1),
    "flux_detect"
  )
})

test_that("shock detection finds a planted flux week", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  fit <- lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    part_weights = sim$part_weights,
    carry = 500,
    flux_carry = 125,
    flux_detect = 0.02,
    seed = 1
  )
  s <- fit$slices
  fw <- which(s$from <= sim$flux_date & s$from + 6 >= sim$flux_date)
  expect_true(any(s$flux[fw + 0:2]))
  expect_false(s$flux[1])
  expect_true(all(s$flux_p >= 0 & s$flux_p <= 1, na.rm = TRUE))
  expect_lte(sum(s$flux[-(fw + 0:2)]), 3)
})

test_that("flux_prior and flux_temper: defaults change nothing, a flat per-slice prior matches the flat prior", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) {
    lineage_fit(
      sim$data,
      sim$info$date,
      sim$info$label,
      part_weights = sim$part_weights,
      carry = 500,
      flux_carry = 125,
      flux_detect = 0.02,
      seed = 1,
      ...
    )
  }
  a <- f()
  b <- f(flux_temper = 1, flux_prior = NULL)
  expect_identical(a$obs, b$obs)
  expect_identical(a$slices, b$slices)
  expect_true(all(is.finite(a$slices$flux_lbf[-1])))
  starts <- as.character(a$slices$from)
  flat <- f(flux_prior = setNames(rep(0.02, length(starts)), starts))
  expect_identical(a$slices$flux, flat$slices$flux)
  # A prior near 1 on every slice and a tiny temper turn the switch on nearly
  # everywhere, which the fit warns about.
  warned <- FALSE
  hi <- withCallingHandlers(
    f(
      flux_prior = setNames(rep(0.99, length(starts)), starts),
      flux_temper = 1e-6
    ),
    lineagedp_flux_everywhere = function(w) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  )
  expect_true(warned)
  expect_gte(mean(hi$slices$flux[-1]), 0.8)
  expect_error(f(flux_temper = 0), "flux_temper")
  expect_error(f(flux_prior = c("2001-01-01" = 0.5)), "starts no slice")
  expect_error(f(flux_prior = setNames(1, starts[2])), "flux_prior")
  expect_error(
    lineage_fit(sim$data, sim$info$date, flux_prior = setNames(0.5, starts[2])),
    "flux_detect"
  )
})

test_that("flux_pool: every item always in, with mass beta x V, is the default switch; a pool changes only the switch", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  f <- function(...) {
    lineage_fit(
      sim$data,
      sim$info$date,
      sim$info$label,
      part_weights = sim$part_weights,
      carry = 500,
      flux_carry = 125,
      flux_detect = 0.02,
      seed = 1,
      smoothing = "all",
      ...
    )
  }
  a <- f()
  items <- unique(as.character(sim$data$item))
  V <- length(unique(paste(sim$data$part, sim$data$item)[sim$data$count > 0]))
  full <- data.frame(item = items, start = "1900-01-01", end = "2100-01-01")
  b <- f(flux_pool = full, flux_pool_mass = 0.03 * V)
  expect_equal(a$slices$flux_lbf, b$slices$flux_lbf, tolerance = 1e-9)
  expect_identical(a$slices$flux, b$slices$flux)
  expect_true(all(b$slices$pool[-1] == V, na.rm = TRUE))
  # Half the items out of the pool: smaller pools reported, the fit still runs.
  half <- data.frame(
    item = items[seq_along(items) %% 2 == 0],
    start = "1900-01-01",
    end = "1900-01-02"
  )
  h <- f(flux_pool = half)
  expect_true(all(h$slices$pool[-1] < V, na.rm = TRUE))
  expect_true(all(is.finite(h$slices$flux_lbf[-1])))
  expect_error(f(flux_pool = data.frame(item = "x")), "flux_pool")
  expect_error(f(flux_pool_mass = 5), "needs `flux_pool`")
  expect_error(
    lineage_fit(sim$data, sim$info$date, flux_pool = full),
    "flux_detect"
  )
})

test_that("a flux switch that is on in nearly every slice warns, once", {
  sim <- simulate_lineages(weeks = 12, obs_per_week = 40, drift = 3, seed = 2)
  fit_it <- function(...) {
    lineage_fit(
      sim$data,
      sim$info$date,
      carry = 5000,
      flux_carry = 50,
      flux_detect = 0.1,
      seed = 1,
      ...
    )
  }
  expect_warning(fit <- fit_it(), class = "lineagedp_flux_everywhere")
  expect_gte(sum(fit$slices$flux_p[-1] > 0.5), 0.8 * (nrow(fit$slices) - 1))
  # The warning changes nothing about the fit.
  quiet <- withCallingHandlers(
    fit_it(),
    lineagedp_flux_everywhere = function(w) invokeRestart("muffleWarning")
  )
  expect_identical(fit$obs, quiet$obs)
  # One warning with restarts, not one per run.
  n <- 0
  withCallingHandlers(
    fit_it(restarts = 2),
    lineagedp_flux_everywhere = function(w) {
      n <<- n + 1
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(n, 1)
})

test_that("a planted flux week and a plain fit don't warn", {
  sim <- simulate_lineages(weeks = 26, flux_week = 13, flux_items = 6, seed = 1)
  expect_no_warning(lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    part_weights = sim$part_weights,
    carry = 500,
    flux_carry = 125,
    flux_detect = 0.02,
    seed = 1
  ))
  expect_no_warning(lineage_fit(sim$data, sim$info$date, seed = 1))
})

test_that("lineage_update() warns on the continued fit", {
  sim <- simulate_lineages(weeks = 12, obs_per_week = 40, drift = 3, seed = 2)
  early <- sim$info$date < min(sim$info$date) + 6 * 7
  first <- suppressWarnings(lineage_fit(
    sim$data[sim$data$obs %in% sim$info$obs[early], ],
    sim$info$date[early],
    carry = 5000,
    flux_carry = 50,
    flux_detect = 0.1,
    seed = 1
  ))
  expect_warning(
    lineage_update(
      first,
      sim$data[sim$data$obs %in% sim$info$obs[!early], ],
      sim$info$date[!early]
    ),
    class = "lineagedp_flux_everywhere"
  )
})
