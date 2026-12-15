# lineage_consensus(): one set of lineages from fits that differ by seed.

# A hand-made lineage_fit with the given lineage per observation.
fake_fit <- function(lineage, ids = sprintf("o%02d", seq_along(lineage))) {
  structure(
    list(
      obs = data.frame(
        obs = ids,
        slice = rep(0L, length(ids)),
        lineage = lineage,
        stringsAsFactors = FALSE
      )
    ),
    class = "lineage_fit"
  )
}

test_that("identical fits give that fit back", {
  z <- c(1, 1, 2, 2, 3)
  cons <- lineage_consensus(list(fake_fit(z), fake_fit(z + 10), fake_fit(z)))
  expect_identical(cons$obs$lineage, c(1L, 1L, 2L, 2L, 3L))
  expect_equal(unname(cons$agreement), c(1, 1, 1))
  expect_identical(cons$runs, 3L)
})

test_that("the majority decides, and matches average linkage on all pairs", {
  # Observation 5 sits with {1, 2} in two fits of three; 6 with {3, 4} in one.
  fits <- list(
    fake_fit(c(1, 1, 2, 2, 1, 3)),
    fake_fit(c(1, 1, 2, 2, 1, 3)),
    fake_fit(c(1, 1, 2, 2, 2, 2))
  )
  cons <- lineage_consensus(fits)
  expect_identical(cons$obs$lineage, c(1L, 1L, 2L, 2L, 1L, 3L))

  # Against the plain computation on the full co-association matrix.
  set.seed(4)
  truth <- rep(1:6, each = 15)
  noisy <- lapply(1:7, function(s) {
    z <- truth
    move <- sample(length(z), 12)
    z[move] <- sample(1:6, 12, replace = TRUE)
    fake_fit(z, sprintf("o%03d", seq_along(z)))
  })
  lab <- vapply(noisy, function(f) f$obs$lineage, numeric(length(truth)))
  co <- Reduce(`+`, lapply(seq_len(ncol(lab)), function(r) {
    outer(lab[, r], lab[, r], `==`)
  })) / ncol(lab)
  hc <- stats::hclust(stats::as.dist(1 - co), method = "average")
  plain <- stats::cutree(hc, h = 0.5 + 1e-9)
  cons <- lineage_consensus(noisy)
  expect_equal(adjusted_rand(cons$obs$lineage, plain), 1)
})

test_that("the order of the fits and of their observations does not matter", {
  set.seed(9)
  fits <- lapply(1:5, function(s) {
    fake_fit(sample(1:4, 40, replace = TRUE), sprintf("o%02d", 1:40))
  })
  a <- lineage_consensus(fits)
  shuffled <- lapply(rev(fits), function(f) {
    f$obs <- f$obs[sample(nrow(f$obs)), ]
    f
  })
  b <- lineage_consensus(shuffled)
  expect_equal(
    adjusted_rand(
      a$obs$lineage,
      b$obs$lineage[match(a$obs$obs, b$obs$obs)]
    ),
    1
  )
})

test_that("it takes lineage_seeds() output and real fits", {
  sim <- simulate_lineages(weeks = 6, obs_per_week = 20)
  runs <- lineage_seeds(sim$data, sim$info$date, sim$info$label, seeds = 1:3)
  cons <- lineage_consensus(runs)
  expect_s3_class(cons, "lineage_consensus")
  expect_identical(cons$obs$obs, runs$fits[[1]]$obs$obs)
  expect_length(cons$agreement, 3)
  expect_output(print(cons), "Consensus of 3 fits")
})

test_that("bad input is refused", {
  z <- c(1, 1, 2)
  expect_error(lineage_consensus(list(fake_fit(z))), "two or more")
  expect_error(
    lineage_consensus(list(fake_fit(z), fake_fit(c(1, 2)))),
    "same observations"
  )
  expect_error(
    lineage_consensus(list(fake_fit(z), fake_fit(z)), cut = 1),
    "`cut`"
  )
})
