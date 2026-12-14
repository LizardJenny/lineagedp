test_that("lineage_bhc separates clearly different groups and cuts at r = 0.5", {
  set.seed(1)
  mk <- function(o, items) data.frame(obs = o, item = items, count = 1)
  a <- do.call(
    rbind,
    lapply(sprintf("a%02d", 1:20), function(o) {
      mk(o, c("x1", "x2", "x3", sample(c("f1", "f2"), 1)))
    })
  )
  b <- do.call(
    rbind,
    lapply(sprintf("b%02d", 1:20), function(o) {
      mk(o, c("y1", "y2", "y3", sample(c("f1", "f2"), 1)))
    })
  )
  d <- rbind(a, b)
  x <- lineage_bhc(d, min_size = 2)
  top <- sub("\\..*", "", x$obs$path)
  expect_equal(adjusted_rand(top, substr(x$obs$obs, 1, 1)), 1)
  expect_s3_class(x, "lineage_bhc")
  # randomized BHC gives the same top split here
  y <- lineage_bhc(d, min_size = 2, exact_max = 10)
  expect_equal(
    adjusted_rand(sub("\\..*", "", y$obs$path), substr(y$obs$obs, 1, 1)),
    1
  )
})

test_that("lineage_bhc runs inside lineages, with time and a holdout", {
  sim <- simulate_lineages(weeks = 6, obs_per_week = 30, seed = 2)
  fit <- lineage_fit(
    sim$data,
    sim$info$date,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights
  )
  ids <- unique(as.character(sim$data$obs))
  h <- setNames(seq_along(ids) %% 5 == 0, ids)
  x <- lineage_bhc(
    sim$data,
    date = setNames(sim$info$date, sim$info$obs),
    fit = fit,
    carry = 5,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    holdout = h
  )
  expect_equal(nrow(x$heldout), sum(h))
  expect_true(all(is.finite(x$heldout$score)))
  lin <- fit$obs$lineage[match(x$obs$obs, fit$obs$obs)]
  expect_equal(sub("\\..*", "", x$obs$path), as.character(lin))
})

test_that("lineage_bhc gives the same tree on any thread count, and with fast terms", {
  sim <- simulate_lineages(weeks = 8, obs_per_week = 25, seed = 3)
  run <- function(threads, fast, exact_max) {
    old <- options(lineagedp.threads = threads, lineagedp.bhc_fast = fast)
    on.exit(options(old))
    lineage_bhc(
      sim$data,
      date = setNames(sim$info$date, sim$info$obs),
      carry = 4,
      half_life = 14,
      item_weights = sim$item_weights,
      part_weights = sim$part_weights,
      exact_max = exact_max
    )
  }
  for (em in c(1500, 60)) {
    a <- run(1, FALSE, em)
    expect_identical(run(3, FALSE, em), a)
    f <- run(3, TRUE, em)
    expect_identical(f$obs$path, a$obs$path)
    expect_equal(f$nodes$logr, a$nodes$logr, tolerance = 1e-8)
  }
})

test_that("lineage_bhc() stops on a missing date with carry > 0 instead of crashing", {
  sim <- simulate_lineages(weeks = 4, obs_per_week = 10, seed = 1)
  dt <- sim$info$date
  dt[3] <- NA
  expect_error(lineage_bhc(sim$data, dt, carry = 5), "needs a date")
})

test_that("lineage_bhc() checks exact_max and handles a large set with no balanced split", {
  sim <- simulate_lineages(weeks = 4, obs_per_week = 30, seed = 1)
  expect_error(lineage_bhc(sim$data, exact_max = 4, min_size = 5), "exact_max")
  expect_error(lineage_bhc(sim$data, exact_max = 20.5), "exact_max")
  # min_size so large that no sample split qualifies: the set is cut in halves,
  # not clustered exactly
  b <- lineage_bhc(sim$data, exact_max = 20, min_size = 10, seed = 2)
  expect_s3_class(b, "lineage_bhc")
  expect_false(anyNA(b$obs$node))
})
