# Restarts: every fit reports each slice's log joint, and restarts keep the run
# where it is highest.

test_that("log_joint is the DP mixture's log joint on a single slice", {
  sim <- simulate_lineages(weeks = 1, obs_per_week = 60, seed = 4)
  fit <- lineage_fit(
    sim$data,
    sim$info$date,
    slice_days = 7,
    alpha = 2,
    beta = 0.05,
    seed = 3
  )
  expect_identical(nrow(fit$slices), 1L)
  d <- sim$data
  d$key <- paste(if (is.null(d$part)) "" else d$part, d$item)
  V <- length(unique(d$key))
  z <- fit$obs$lineage[match(d$obs, fit$obs$obs)]
  n_k <- table(fit$obs$lineage)
  n <- sum(n_k)
  alpha <- 2
  b <- 0.05
  prior <- length(n_k) *
    log(alpha) +
    sum(lgamma(n_k)) -
    sum(log(alpha + 0:(n - 1)))
  lik <- 0
  for (k in names(n_k)) {
    cnt <- tapply(d$count[z == as.integer(k)], d$key[z == as.integer(k)], sum)
    lik <- lik +
      lgamma(V * b) -
      lgamma(sum(cnt) + V * b) +
      sum(lgamma(cnt + b) - lgamma(b))
  }
  expect_equal(fit$slices$log_joint, prior + lik, tolerance = 1e-8)
})

test_that("restarts = 1 is the plain fit, and restarts keep the run with the highest log joint", {
  sim <- simulate_lineages(weeks = 6, obs_per_week = 30, seed = 2)
  base <- lineage_fit(sim$data, sim$info$date, seed = 5)
  one <- lineage_fit(sim$data, sim$info$date, seed = 5, restarts = 1)
  expect_identical(one$obs, base$obs)
  expect_null(one$restarts)
  expect_true(all(is.finite(base$slices$log_joint)))

  fit <- lineage_fit(sim$data, sim$info$date, seed = 5, restarts = 3)
  r <- fit$restarts
  expect_identical(r$seed, c(5, 100005, 200005))
  expect_equal(r$log_joint[1], sum(base$slices$log_joint))
  expect_identical(which(r$chosen), which.max(r$log_joint))
  kept <- lineage_fit(sim$data, sim$info$date, seed = r$seed[r$chosen])
  expect_identical(fit$obs$lineage, kept$obs$lineage)
  expect_equal(sum(fit$slices$log_joint), max(r$log_joint))
  expect_identical(fit$params$seed, 5)
  expect_identical(fit$params$restarts, 3)
})

test_that("restarts is checked", {
  sim <- simulate_lineages(weeks = 2, obs_per_week = 10, seed = 1)
  expect_error(lineage_fit(sim$data, sim$info$date, restarts = 0), "restarts")
  expect_error(lineage_fit(sim$data, sim$info$date, restarts = 1.5), "restarts")
})

test_that("greedy sweeps end each slice at a local mode of its log joint", {
  sim <- simulate_lineages(weeks = 4, obs_per_week = 40, seed = 6)
  base <- lineage_fit(sim$data, sim$info$date, seed = 2, beta = 0.5)
  expect_identical(
    lineage_fit(sim$data, sim$info$date, seed = 2, beta = 0.5, greedy = 0)$obs,
    base$obs
  )
  g1 <- lineage_fit(sim$data, sim$info$date, seed = 2, beta = 0.5, greedy = 1)
  g2 <- lineage_fit(sim$data, sim$info$date, seed = 2, beta = 0.5, greedy = 20)
  # Greedy moves never lower a slice's log joint, given the slices before it; on
  # the first slice, which has none, the greedy fit is at least as good as the
  # sampled one it starts from.
  expect_gte(g1$slices$log_joint[1], base$slices$log_joint[1])
  expect_gte(g2$slices$log_joint[1], g1$slices$log_joint[1])
  # At a mode, one more greedy sweep moves nothing.
  g3 <- lineage_fit(sim$data, sim$info$date, seed = 2, beta = 0.5, greedy = 21)
  expect_identical(g3$obs$lineage, g2$obs$lineage)
  expect_identical(g2$params$greedy, 20)
  expect_error(lineage_fit(sim$data, sim$info$date, greedy = -1), "greedy")
})
