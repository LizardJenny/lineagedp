sim <- simulate_lineages(weeks = 6, obs_per_week = 25, seed = 3)

brute_assign <- function(cost) {
  # Lowest total over every assignment of rows to distinct columns (rows <=
  # columns).
  perms <- function(v, k) {
    if (k == 0) {
      return(list(integer(0)))
    }
    out <- list()
    for (x in v) {
      for (p in perms(setdiff(v, x), k - 1)) {
        out[[length(out) + 1]] <- c(x, p)
      }
    }
    out
  }
  ps <- perms(seq_len(ncol(cost)), nrow(cost))
  min(vapply(
    ps,
    function(p) sum(cost[cbind(seq_len(nrow(cost)), p)]),
    numeric(1)
  ))
}

test_that("hungarian() finds the cheapest assignment", {
  expect_equal(
    hungarian(matrix(c(4, 1, 3, 2, 0, 5, 3, 2, 2), 3, byrow = TRUE)),
    c(2L, 1L, 3L)
  )
  set.seed(1)
  for (k in 1:20) {
    n <- sample(1:4, 1)
    m <- sample(n:5, 1)
    cost <- matrix(stats::runif(n * m), n, m)
    a <- hungarian(cost)
    expect_false(anyDuplicated(a) > 0)
    expect_equal(sum(cost[cbind(seq_len(n), a)]), brute_assign(cost))
  }
  # More rows than columns: the extra rows get 0.
  a <- hungarian(matrix(c(1, 5, 2, 9, 9, 0), 3, 2))
  expect_equal(sum(a == 0), 1)
  expect_equal(sort(a[a > 0]), 1:2)
  expect_equal(hungarian(matrix(numeric(0), 2, 0)), c(0L, 0L))
})

test_that("the C++ hungarian() is the R one step for step", {
  set.seed(2)
  for (k in 1:300) {
    n <- sample(0:9, 1)
    m <- sample(0:9, 1)
    cost <- matrix(
      if (k %% 3) stats::runif(n * m) else round(stats::runif(n * m), 1),
      n,
      m
    ) # ties too
    expect_identical(hungarian(cost), hungarian_r(cost))
  }
})

test_that("the weekly's C++ mixes, centres and costs are the R ones bit for bit", {
  data <- sim$data
  ids <- unique(as.character(data$obs))
  old <- obs_mixes_r(data, ids, sim$item_weights, sim$part_weights)
  new <- obs_mixes(data, ids, sim$item_weights, sim$part_weights)
  tokens <- sort(unique(paste(data$part, as.character(data$item), sep = "\r")))
  as_named <- function(m) stats::setNames(m$val, tokens[m$tok])
  packed <- lapply(seq_along(ids), function(i) {
    e <- seq_len(new$start[i + 1] - new$start[i]) + new$start[i]
    list(tok = new$tok[e], val = new$val[e])
  })
  plain <- function(v) stats::setNames(as.vector(v), names(v))
  for (i in seq_along(ids)) {
    expect_identical(as_named(packed[[i]]), plain(old[[i]]))
  }
  set.seed(3)
  clusters <- lapply(1:30, function(k) sample(length(ids), sample(1:25, 1)))
  centres <- weekly_centres_cpp(clusters, new$start, new$tok, new$val)
  centres_r <- lapply(clusters, function(m) mix_centre_r(old[m]))
  for (k in seq_along(clusters)) {
    expect_identical(as_named(centres[[k]]), plain(centres_r[[k]]))
  }
  costs <- weekly_costs_cpp(centres[1:10], centres[11:30])
  costs_r <- outer(
    1:10,
    11:30,
    Vectorize(function(i, j) mix_distance_r(centres_r[[i]], centres_r[[j]]))
  )
  expect_identical(costs, costs_r)
})

# The weekly's speed-ups (per-slice rows found once, the bookkeeping in C++)
# must not change a single link. These were recorded with lineagedp before them
# (main at 36037fc).
test_that("weekly fits are bit for bit those from before the speed-ups", {
  skip_if_not_installed("jsonlite")
  want <- jsonlite::read_json(
    test_path("recorded", "weekly-lineages.json"),
    simplifyVector = TRUE
  )
  sim21 <- simulate_lineages(weeks = 8, obs_per_week = 60, seed = 21)
  a <- lineage_baseline(
    sim21$data,
    sim21$info$date,
    sim21$info$label,
    method = "weekly",
    item_weights = sim21$item_weights,
    part_weights = sim21$part_weights,
    seed = 3,
    rng = "mulberry32"
  )
  b <- lineage_baseline(
    sim21$data,
    sim21$info$date,
    method = "weekly",
    memory = 2,
    link_threshold = 0.6,
    min_size = 3,
    seed = 4,
    rng = "mulberry32"
  )
  expect_identical(a$obs$lineage, as.integer(want$a))
  expect_identical(b$obs$lineage, as.integer(want$b))
  expect_equal(a$links$distance, want$a_dist)
  expect_equal(b$links$distance, want$b_dist)
})

test_that("rcrp is the sampler with the decayed counts carried and no fixed carry", {
  f <- lineage_baseline(sim$data, sim$info$date, method = "rcrp", seed = 2)
  g <- fit_temporal(
    sim$data,
    sim$info$date,
    carry = 0,
    flux_carry = 0,
    rho = 1,
    seed = 2
  )
  expect_s3_class(f, "lineage_baseline")
  expect_s3_class(f, "lineage_fit")
  expect_equal(f$obs$lineage, g$obs$lineage)
  expect_equal(f$params$method, "rcrp")
  expect_equal(f$params$rho, 1)
  # The main model is unchanged by the port: rho = 0 is lineage_fit().
  expect_equal(
    lineage_fit(sim$data, sim$info$date, seed = 2)$obs$lineage,
    fit_temporal(sim$data, sim$info$date, seed = 2, rho = 0)$obs$lineage
  )
  # Same seed, same lineages; names and the name-grouped start pass through.
  expect_equal(
    lineage_baseline(
      sim$data,
      sim$info$date,
      method = "rcrp",
      seed = 2
    )$obs$lineage,
    f$obs$lineage
  )
  named <- lineage_baseline(
    sim$data,
    sim$info$date,
    sim$info$label,
    method = "rcrp",
    group_start = FALSE
  )
  expect_false(named$params$group_start)
  expect_true(length(named$params$labels_used) > 0)
})

test_that("carry = 0 is only allowed with the decayed counts carried", {
  expect_error(lineage_fit(sim$data, sim$info$date, carry = 0), "positive")
  expect_error(fit_temporal(sim$data, sim$info$date, rho = -1), "rho")
})

test_that("static fits every observation in one slice and reports them in weekly slices", {
  f <- lineage_baseline(sim$data, sim$info$date, method = "static", seed = 4)
  g <- lineage_fit(sim$data, sim$info$date, slice_days = 1000, seed = 4)
  expect_equal(f$obs$lineage, g$obs$lineage)
  expect_equal(max(f$obs$slice), 6)
  expect_equal(sum(f$slices$n), nrow(f$obs))
  expect_equal(sum(f$clusters$n), nrow(f$obs))
  expect_true(all(
    c("obs", "date", "label", "slice", "lineage") %in% names(f$obs)
  ))
  expect_equal(nrow(lineages(f)), length(unique(f$obs$lineage)))
})

test_that("weekly links each slice's own fit", {
  # min_size = 1: no rogue observations, so every slice's own clusters are
  # linked whole.
  f <- lineage_baseline(
    sim$data,
    sim$info$date,
    method = "weekly",
    seed = 5,
    min_size = 1
  )
  ids <- f$obs$obs
  for (s in unique(f$obs$slice)) {
    keep <- f$obs$slice == s
    own <- lineage_fit(
      sim$data[sim$data$obs %in% ids[keep], ],
      f$obs$date[keep],
      slice_days = 1000,
      seed = 5
    )
    # Within a slice, the linked lineages are the slice's own clusters: two are
    # never linked to one lineage.
    expect_equal(adjusted_rand(f$obs$lineage[keep], own$obs$lineage), 1)
  }
  expect_equal(sort(unique(f$obs$lineage)), seq_len(max(f$obs$lineage)))
  expect_true(all(is.na(f$links$distance) | f$links$distance <= 0.39))
  f5 <- lineage_baseline(sim$data, sim$info$date, method = "weekly", seed = 5)
  expect_true(all(f5$links$n >= 5))

  # Threshold 0: nothing is linked, so every cluster opens a lineage of its own.
  apart <- lineage_baseline(
    sim$data,
    sim$info$date,
    method = "weekly",
    seed = 5,
    link_threshold = 0
  )
  expect_true(all(is.na(apart$links$distance)))
  expect_equal(length(unique(apart$links$lineage)), nrow(apart$links))
  # Clusters below min_size are rogue: one lineage per observation.
  big <- lineage_baseline(
    sim$data,
    sim$info$date,
    method = "weekly",
    seed = 5,
    min_size = 1000
  )
  expect_equal(length(unique(big$obs$lineage)), nrow(big$obs))
  expect_equal(nrow(big$links), 0)
})

test_that("held-out observations are scored by every method", {
  held <- seq_len(nrow(sim$info)) %% 4 == 0
  for (m in c("rcrp", "static", "weekly")) {
    f <- lineage_baseline(sim$data, sim$info$date, method = m, holdout = held)
    expect_setequal(f$heldout$obs, sim$info$obs[held])
    expect_true(all(is.na(f$obs$lineage[held])))
    expect_true(all(is.finite(f$heldout$within)))
  }
})

test_that("bad arguments are refused", {
  expect_error(
    lineage_baseline(
      sim$data,
      sim$info$date,
      method = "weekly",
      link_threshold = 2
    ),
    "link_threshold"
  )
  expect_error(
    lineage_baseline(sim$data, sim$info$date, method = "weekly", memory = 0),
    "memory"
  )
  expect_error(lineage_baseline(sim$data, sim$info$date, method = "nope"))
})

test_that("lineage_tune() tunes each baseline", {
  for (m in c("rcrp", "static", "weekly")) {
    tu <- lineage_tune(
      sim$data,
      sim$info$date,
      model = "baseline",
      method = m,
      n = 2,
      seeds = 1:2,
      truth = sim$info$lineage
    )
    expect_s3_class(tu, "lineage_tune")
    expect_equal(tu$method, m)
    expect_true(all(is.na(tu$results$error)))
    expect_equal(names(tu$criteria), c("heldout", "stability", "labels"))
    expect_equal(tu$recommended$method, m)
    expect_true(all(
      names(tune_space("baseline", labels = FALSE, method = m)) %in%
        names(tu$space)
    ))
    refit <- do.call(
      lineage_baseline,
      c(list(sim$data, sim$info$date), tu$recommended)
    )
    expect_s3_class(refit, "lineage_baseline")
    expect_output(print(tu), "lineage_baseline")
  }
  expect_true(
    "link_threshold" %in% names(tune_space("baseline", method = "weekly"))
  )
  expect_true("half_life" %in% names(tune_space("baseline", method = "rcrp")))
  expect_false(
    "half_life" %in% names(tune_space("baseline", method = "static"))
  )
  expect_error(
    lineage_tune(
      sim$data,
      sim$info$date,
      model = "baseline",
      space = list(method = c("rcrp", "static"))
    ),
    "one baseline"
  )
  expect_error(
    lineage_tune(
      sim$data,
      sim$info$date,
      model = "baseline",
      method = "pooled"
    ),
    "method"
  )
  # Tempering can be tuned for a baseline as for lineage_fit(), without the
  # held-out score.
  tu <- suppressWarnings(lineage_tune(
    sim$data,
    sim$info$date,
    model = "baseline",
    method = "static",
    n = 2,
    space = list(evidence = c(0.5, 1)),
    criteria = "stability"
  ))
  expect_true(all(is.na(tu$results$error)))
})
