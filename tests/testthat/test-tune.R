# lineage_tune(): search, criteria, recommendation and methods.

sim <- simulate_lineages(
  weeks = 8,
  obs_per_week = 25,
  births = 5,
  offshoots = NULL,
  seed = 2
)

tune_sim <- function(...) {
  lineage_tune(
    sim$data,
    sim$info$date,
    sim$info$label,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    ...
  )
}

test_that("random search fits the current settings and n draws, inside the ranges", {
  tuned <- tune_sim(n = 6)
  r <- tuned$results
  expect_s3_class(tuned, "lineage_tune")
  expect_identical(r$config, 0:6)
  expect_identical(names(tuned$criteria), c("heldout", "stability"))
  expect_true(all(
    c(
      "alpha",
      "carry",
      "half_life",
      "beta",
      "label_weight",
      "heldout",
      "stability",
      "lineages",
      "pareto",
      "score",
      "seconds",
      "error"
    ) %in%
      names(r)
  ))

  # Configuration 0 is lineage_fit()'s defaults.
  expect_equal(
    unlist(r[1, c("alpha", "carry", "half_life", "beta", "label_weight")]),
    c(alpha = 3, carry = 500, half_life = 7, beta = 0.03, label_weight = 1)
  )
  draws <- r[-1, ]
  expect_true(all(draws$carry >= 100 & draws$carry <= 2000))
  expect_true(all(draws$beta >= 0.01 & draws$beta <= 0.1))
  expect_true(all(is.na(r$error)))
  expect_true(all(r$stability >= -1 & r$stability <= 1))
  expect_true(all(r$heldout < 0))
  expect_true(any(r$pareto))
  expect_true(r$pareto[tuned$best])
})

test_that("the same seed gives the same search, and the global random stream is left alone", {
  set.seed(42)
  before <- .Random.seed
  a <- tune_sim(n = 3)
  expect_identical(.Random.seed, before)
  b <- tune_sim(n = 3)
  expect_identical(
    a$results[, -which(names(a$results) == "seconds")],
    b$results[, -which(names(b$results) == "seconds")]
  )
  c2 <- tune_sim(n = 3, seed = 2)
  expect_false(identical(a$results$carry, c2$results$carry))
})

test_that("the held-out score of a configuration is lineage_fit()'s own", {
  hold <- seq_len(nrow(sim$info)) %% 4 == 0
  tuned <- tune_sim(
    space = list(carry = c(100, 2000)),
    search = "grid",
    holdout = hold,
    seeds = 1:2
  )
  r <- tuned$results
  expect_identical(r$carry, c(500, 100, 2000))
  one <- function(carry, seed) {
    f <- lineage_fit(
      sim$data,
      sim$info$date,
      sim$info$label,
      item_weights = sim$item_weights,
      part_weights = sim$part_weights,
      carry = carry,
      holdout = hold,
      seed = seed
    )
    f
  }
  f1 <- one(100, 1)
  f2 <- one(100, 2)
  expect_equal(
    r$heldout[2],
    mean(c(mean(f1$heldout$ahead), mean(f2$heldout$ahead)))
  )
  expect_equal(r$stability[2], adjusted_rand(f1$obs$lineage, f2$obs$lineage))
})

test_that("grid search crosses every value, and ranges give grid_points values", {
  tuned <- tune_sim(
    space = list(carry = c(200, 800), beta = tune_range(0.01, 0.1, log = TRUE)),
    search = "grid",
    grid_points = 3,
    seeds = 1:2
  )
  r <- tuned$results
  expect_equal(nrow(r), 1 + 2 * 3)
  expect_equal(sort(unique(r$beta[-1])), c(0.01, 0.032, 0.1))
})

test_that("a table of configurations is fitted row by row as given", {
  tab <- data.frame(carry = c(200, 800, 500), beta = c(0.01, 0.1, 0.03))
  tuned <- tune_sim(space = tab, seeds = 1:2)
  r <- tuned$results
  # Configuration 0 is the defaults (carry 500, beta 0.03): the third row
  # equals it and is dropped.
  expect_equal(nrow(r), 3)
  expect_equal(r$carry, c(500, 200, 800))
  expect_equal(r$beta, c(0.03, 0.01, 0.1))
  expect_identical(tuned$search, "table")
  expect_equal(tuned$space, list(carry = c(200, 500, 800), beta = c(0.01, 0.03, 0.1)))
  expect_output(print(tuned), "from a table")
  expect_s3_class(summary(tuned), "summary.lineage_tune")
  expect_error(tune_sim(space = data.frame(nonsense = 1:2)), "not a setting")
  expect_error(tune_sim(space = data.frame(carry = c(1, NA))), "none missing")
  expect_error(tune_sim(space = data.frame(carry = numeric())), "one or more rows")
})

test_that("labels, halves and custom criteria are scored, and labels match adjusted_rand()", {
  n_lin <- function(f) nrow(lineages(f, 5))
  tuned <- tune_sim(
    space = list(carry = c(100, 500)),
    search = "grid",
    seeds = 1,
    criteria = list("labels", "halves", fewer = function(f) -n_lin(f)),
    truth = sim$info$lineage
  )
  r <- tuned$results
  expect_identical(names(tuned$criteria), c("labels", "halves", "fewer"))
  f <- lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    carry = 100
  )
  expect_equal(
    r$labels[r$carry == 100],
    adjusted_rand(f$obs$lineage, sim$info$lineage)
  )
  expect_equal(r$fewer[r$carry == 100], -n_lin(f))
  expect_true(all(r$halves > 0.5 & r$halves <= 1))
})

test_that("results do not depend on the backend or the number of cores", {
  skip_on_cran()
  base <- tune_sim(n = 4)
  drop <- function(r) r[, setdiff(names(r), "seconds")]
  if (.Platform$OS.type == "unix") {
    forked <- tune_sim(n = 4, cores = 2, backend = "multicore")
    expect_identical(drop(forked$results), drop(base$results))
  }
  skip_if_not_installed("future.apply")
  old <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old))
  fut <- tune_sim(n = 4)
  expect_identical(drop(fut$results), drop(base$results))
})

test_that("the recommendation follows `select`", {
  tuned <- tune_sim(n = 5)
  r <- tuned$results
  first <- tune_sim(n = 5, select = "first")
  expect_equal(first$best, which.max(r$heldout))
  mine <- tune_sim(n = 5, select = function(results) which.max(results$carry))
  expect_equal(mine$recommended$carry, max(r$carry))
  # The recommendation carries the fixed arguments along, so it refits directly.
  expect_identical(mine$recommended$item_weights, sim$item_weights)
  fit <- do.call(
    lineage_fit,
    c(list(sim$data, sim$info$date, sim$info$label), mine$recommended)
  )
  expect_s3_class(fit, "lineage_fit")
})

test_that("Pareto front and rank score", {
  s <- cbind(a = c(1, 2, 3, 2), b = c(3, 2, 1, 1))
  expect_identical(lineagedp:::pareto_front(s), c(TRUE, TRUE, TRUE, FALSE))
  # Percentile ranks: a gives 0, 1/2, 1, 1/2; b gives 1, 2/3, 1/6, 1/6.
  expect_equal(lineagedp:::rank_score(s), c(1 / 2, 7 / 12, 7 / 12, 1 / 3))
  expect_equal(lineagedp:::rank_score(cbind(a = 1:3)), c(0, 0.5, 1))
})

test_that("weights and tempering can be tuned, but not scored by held-out prediction", {
  expect_error(tune_sim(space = list(part_weight = c(0.3, 1))), "held")
  tuned <- tune_sim(
    space = list(
      part_weight = c(0.3, 1),
      item_weight = c(0.1, 1),
      evidence = c(0.5, 1)
    ),
    search = "grid",
    criteria = "stability"
  )
  r <- tuned$results
  expect_equal(r$part_weight[1], 0.55)
  expect_equal(r$item_weight[1], 0.3)
  expect_equal(r$evidence[1], 1)
  expect_equal(nrow(r), 9)

  # The extra settings are the same fit as weights given directly.
  ones <- sim$item_weights
  ones[] <- 1
  f <- lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    item_weights = ones,
    part_weights = c(secondary = 0.3),
    seed = 1
  )
  g <- lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    item_weights = ones,
    part_weights = c(secondary = 0.3),
    seed = 2
  )
  row <- r$part_weight == 0.3 & r$item_weight == 1 & r$evidence == 1
  expect_equal(r$stability[row], adjusted_rand(f$obs$lineage, g$obs$lineage))
  expect_equal(
    r$lineages[row],
    mean(c(nrow(lineages(f, 5)), nrow(lineages(g, 5))))
  )
})

test_that("variants can be tuned inside a fit", {
  sim3 <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
  fit <- lineage_fit(
    sim3$data,
    sim3$info$date,
    sim3$info$label,
    item_weights = sim3$item_weights,
    part_weights = sim3$part_weights
  )
  tuned <- lineage_tune(
    sim3$data,
    model = "variants",
    fit = fit,
    item_weights = sim3$item_weights,
    part_weights = sim3$part_weights,
    n = 4
  )
  r <- tuned$results
  expect_identical(names(tuned$criteria), "stability")
  expect_true("variants" %in% names(r))
  expect_equal(
    unlist(r[1, c("evidence", "alpha", "carry", "base", "min_size")]),
    c(evidence = 0.35, alpha = 0.5, carry = 500, base = 50, min_size = 5)
  )
  expect_error(
    lineage_tune(
      sim3$data,
      model = "variants",
      fit = fit,
      criteria = "heldout"
    ),
    "lineages only"
  )
  v <- do.call(
    lineage_variants,
    c(list(fit = fit, data = sim3$data), tuned$recommended)
  )
  expect_s3_class(v, "lineage_variants")
})

test_that("bad input is refused with a clear message", {
  expect_error(tune_sim(space = list(nonsense = 1:2)), "not a setting")
  expect_error(tune_sim(space = list(carry = c(1, NA))), "vector of values")
  expect_error(tune_sim(seeds = 1, criteria = "stability"), "two or more")
  expect_error(tune_sim(criteria = "labels"), "truth")
  expect_error(tune_sim(criteria = "nope"), "each criterion")
  expect_error(tune_sim(criteria = list(function(f) 1)), "need names")
  expect_error(
    tune_sim(seed = 3, space = list(carry = 1:2), holdout = 2),
    "share"
  )
  expect_error(
    lineage_tune(
      sim$data,
      sim$info$date,
      space = list(item_weight = 1:2),
      criteria = "stability"
    ),
    "item_weights"
  )
  expect_error(tune_range(2, 1), "lower")
  expect_error(tune_range(0, 1, log = TRUE), "positive")
  # A configuration that fails is reported, not fatal.
  expect_warning(
    r <- tune_sim(
      space = list(carry = c(-1, 100)),
      search = "grid",
      seeds = 1:2
    )$results,
    "failed"
  )
  expect_true(!is.na(r$error[r$carry == -1]))
})

test_that("print, summary and plot work", {
  tuned <- tune_sim(n = 5, truth = sim$info$lineage)
  expect_output(print(tuned), "recommended")
  s <- summary(tuned)
  expect_s3_class(s, "summary.lineage_tune")
  expect_setequal(unique(s$effects$setting), names(tuned$space))
  expect_output(print(s), "Recommended")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(tuned))
  expect_invisible(plot(tuned, type = "criteria"))
  expect_invisible(plot(tuned, criterion = "labels"))
})

test_that("tune_space() sets time ranges in slices and adds dormant_half_life when it is on", {
  weekly <- tune_space(labels = FALSE)
  expect_equal(unlist(weekly$half_life[c("lower", "upper")]), c(lower = 3.5, upper = 14))
  expect_false("dormant_half_life" %in% names(weekly))
  quarterly <- tune_space(labels = FALSE, slice_days = 91, dormant = TRUE)
  expect_equal(unlist(quarterly$half_life[c("lower", "upper")]), c(lower = 45.5, upper = 182))
  expect_equal(
    unlist(quarterly$dormant_half_life[c("lower", "upper")]),
    c(lower = 91, upper = 728)
  )
  expect_equal(
    unlist(tune_space("baseline", slice_days = 28)$half_life[c("lower", "upper")]),
    c(lower = 14, upper = 56)
  )
  expect_error(tune_space(slice_days = 0), "slice_days")

  # lineage_tune() searches dormant_half_life only when it is turned on (a
  # finite value given), not by lineage_fit()'s default or with Inf, and
  # scales by the slice_days it is given.
  default <- lineage_tune(sim$data, sim$info$date, n = 2)
  expect_false("dormant_half_life" %in% names(default$space))
  on <- lineage_tune(
    sim$data,
    sim$info$date,
    n = 2,
    slice_days = 14,
    dormant_half_life = 14
  )
  expect_true("dormant_half_life" %in% names(on$space))
  expect_equal(on$space$half_life$upper, 28)
  expect_equal(on$results$dormant_half_life[1], 14)
  draws <- on$results$dormant_half_life[-1]
  expect_true(all(draws >= 14 & draws <= 112))
  off <- lineage_tune(sim$data, sim$info$date, n = 2, dormant_half_life = Inf)
  expect_false("dormant_half_life" %in% names(off$space))
  rcrp <- lineage_tune(sim$data, sim$info$date, n = 2, model = "baseline")
  expect_false("dormant_half_life" %in% names(rcrp$space))
})

test_that("tune_space() follows labels and flux dates", {
  expect_false("label_weight" %in% names(tune_space(labels = FALSE)))
  expect_true("flux_carry" %in% names(tune_space(flux = TRUE)))
  expect_true("evidence" %in% names(tune_space("variants")))
  no_labels <- lineage_tune(
    sim$data,
    sim$info$date,
    n = 2,
    flux_dates = "2031-12-01"
  )
  expect_true("flux_carry" %in% names(no_labels$space))
  expect_false("label_weight" %in% names(no_labels$space))
})

test_that("lineage_ncrp() can be tuned, scored by its own held-out walk down the tree", {
  st <- simulate_tree(weeks = 8, per_week = 40, roots = 2, seed = 6)
  dt <- stats::setNames(st$info$date, st$info$obs)
  hold <- stats::setNames(seq_len(nrow(st$info)) %% 5 == 0, st$info$obs)
  space <- list(gamma = c(1, 10), half_life = c(7, 14))
  tuned <- lineage_tune(
    st$data,
    dt,
    model = "ncrp",
    space = space,
    search = "grid",
    holdout = hold,
    seeds = 1:2,
    sweeps = 8
  )
  r <- tuned$results
  expect_s3_class(tuned, "lineage_tune")
  expect_identical(names(tuned$criteria), c("heldout", "stability"))
  expect_true(all(
    c("gamma", "half_life", "heldout", "stability", "lineages", "nodes") %in%
      names(r)
  ))
  expect_true(all(is.na(r$error)))
  # Configuration 0 is lineage_ncrp()'s defaults, and every grid point is
  # fitted.
  expect_equal(
    unlist(r[1, c("gamma", "half_life")]),
    c(gamma = 3, half_life = 7)
  )
  expect_equal(nrow(r), 5)
  expect_true(all(r$nodes >= r$lineages))

  # The held-out score and the stability are lineage_ncrp()'s own.
  one <- function(seed) {
    lineage_ncrp(
      st$data,
      dt,
      gamma = 10,
      half_life = 14,
      holdout = hold,
      sweeps = 8,
      seed = seed
    )
  }
  f1 <- one(1)
  f2 <- one(2)
  k <- which(r$gamma == 10 & r$half_life == 14)
  expect_equal(
    r$heldout[k],
    mean(c(mean(f1$heldout$ahead), mean(f2$heldout$ahead)))
  )
  placed <- !is.na(f1$obs$path)
  expect_equal(
    r$stability[k],
    adjusted_rand(f1$obs$path[placed], f2$obs$path[placed])
  )

  # With depth, trees are compared cut at that depth.
  top <- lineage_tune(
    st$data,
    dt,
    model = "ncrp",
    space = list(gamma = c(1, 10)),
    search = "grid",
    holdout = hold,
    seeds = 1:2,
    sweeps = 8,
    depth = 1,
    truth = sub("\\..*$", "", st$info$path)
  )
  expect_identical(names(top$criteria), c("heldout", "stability", "labels"))
  k <- which(top$results$gamma == 10)
  expect_equal(
    top$results$labels[k] * 2,
    sum(vapply(
      1:2,
      function(s) {
        o <- ncrp_cut(
          lineage_ncrp(
            st$data,
            dt,
            gamma = 10,
            holdout = hold,
            sweeps = 8,
            seed = s
          ),
          1
        )$obs
        o <- o[!is.na(o$cut), ]
        adjusted_rand(
          o$cut,
          sub("\\..*$", "", st$info$path)[match(o$obs, st$info$obs)]
        )
      },
      numeric(1)
    ))
  )
  expect_equal(top$depth, 1)

  # The recommendation refits.
  f <- do.call(lineage_ncrp, c(list(st$data, dt), tuned$recommended))
  expect_s3_class(f, "lineage_ncrp")
  expect_output(print(tuned), "lineage_ncrp")
})

test_that("tune_space(\"ncrp\") covers the tree prior and the time settings", {
  sp <- tune_space("ncrp")
  expect_true(all(
    c(
      "gamma",
      "lambda",
      "stop",
      "stop_strength",
      "carry",
      "half_life",
      "base",
      "beta",
      "label_weight"
    ) %in%
      names(sp)
  ))
  expect_false("label_weight" %in% names(tune_space("ncrp", labels = FALSE)))
  expect_error(lineage_tune(sim$data, sim$info$date, depth = 1), "ncrp")
  st <- simulate_tree(weeks = 4, per_week = 20, seed = 7)
  expect_error(
    lineage_tune(st$data, st$info$date, model = "ncrp", depth = 0),
    "`depth`"
  )
  expect_error(
    lineage_tune(
      st$data,
      st$info$date,
      model = "ncrp",
      space = list(alpha = 1:2)
    ),
    "lineage_ncrp"
  )
})

test_that("stability leaves out seed pairs that split nothing, for variants and trees only", {
  expect_equal(stability_score(c(0.8, NA, 0.6), TRUE), 0.7)
  expect_identical(
    stability_score(c(NA_real_, NA_real_, NA_real_), TRUE),
    NA_real_
  )
  expect_identical(stability_score(c(0.8, NA, 0.6), FALSE), NA_real_)
  expect_equal(stability_score(c(0.8, 0.6), FALSE), 0.7)
})
