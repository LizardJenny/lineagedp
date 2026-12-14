test_that("parse_paths splits names and expands aliases", {
  al <- list(A = "", B = "", BA = "B.1.1.529", XBB = list("BJ.1", "BM.1.1.1"))
  p <- parse_paths(c("BA.2.12.1", "B.1.1.7", "XBB.1.5", NA, ""), alias = al)
  expect_equal(p[[1]], c("B", "1", "1", "529", "2", "12", "1"))
  expect_equal(p[[2]], c("B", "1", "1", "7"))
  expect_equal(p[[3]], c("XBB", "1", "5"))
  expect_length(p[[4]], 0)
  expect_length(p[[5]], 0)
})

test_that("lineage_ncrp recovers a simulated tree better than one level does", {
  sim <- simulate_tree(weeks = 16, per_week = 100, seed = 2)
  dt <- setNames(sim$info$date, sim$info$obs)
  fit <- lineage_ncrp(sim$data, dt, split_merge = 10, sweeps = 15, seed = 1)
  expect_s3_class(fit, "lineage_ncrp")
  expect_false(anyNA(fit$obs$path))
  # every path runs through the node table
  ends <- as.integer(sub(".*\\.", "", fit$obs$path))
  expect_equal(ends, fit$obs$node)
  expect_true(all(fit$nodes$parent %in% c(0, fit$nodes$node)))
  truth <- setNames(sim$info$path, sim$info$obs)[fit$obs$obs]
  flat <- lineage_fit(sim$data, dt)
  expect_gt(
    adjusted_rand(fit$obs$path, truth),
    adjusted_rand(flat$obs$lineage, truth)
  )
  # same seed, same fit
  again <- lineage_ncrp(sim$data, dt, split_merge = 10, sweeps = 15, seed = 1)
  expect_identical(again$obs$path, fit$obs$path)
})

test_that("ncrp_cut gives the partition at a depth", {
  sim <- simulate_tree(weeks = 10, per_week = 60, seed = 3)
  fit <- lineage_ncrp(
    sim$data,
    setNames(sim$info$date, sim$info$obs),
    split_merge = 5,
    sweeps = 10
  )
  top <- ncrp_cut(fit, 1)
  expect_equal(top$obs$cut, sub("\\..*$", "", fit$obs$path))
  expect_true(is.integer(top$obs$lineage))
  expect_equal(
    length(unique(ncrp_cut(fit, 99)$obs$lineage)),
    length(unique(fit$obs$path))
  )
})

test_that("with max_depth = 1 it is a one-level fit comparable to lineage_fit", {
  sim <- simulate_lineages(weeks = 16, seed = 4)
  a <- lineage_fit(
    sim$data,
    sim$info$date,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    carry = 300,
    half_life = 7,
    alpha = 3
  )
  b <- lineage_ncrp(
    sim$data,
    sim$info$date,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    carry = 300,
    half_life = 7,
    gamma = 3,
    max_depth = 1
  )
  expect_true(all(b$obs$depth == 1))
  ra <- adjusted_rand(a$obs$lineage, sim$info$lineage)
  rb <- adjusted_rand(b$obs$path, sim$info$lineage)
  expect_lt(abs(ra - rb), 0.15)
})

test_that("names as paths count as evidence, and held-out scores are finite", {
  sim <- simulate_tree(weeks = 12, per_week = 80, seed = 5)
  dt <- setNames(sim$info$date, sim$info$obs)
  # names: the true path cut to two levels
  nm <- setNames(
    sub("^([^.]+(\\.[^.]+)?).*$", "\\1", sim$info$path),
    sim$info$obs
  )
  held <- setNames(seq_len(nrow(sim$info)) %% 10 == 0, sim$info$obs)
  fit <- lineage_ncrp(
    sim$data,
    dt,
    label = nm,
    min_label = 2,
    label_weight = 20,
    holdout = held,
    split_merge = 5,
    sweeps = 10
  )
  expect_equal(sort(fit$heldout$obs), sort(names(held)[held]))
  expect_true(
    all(is.finite(fit$heldout$ahead)) && all(is.finite(fit$heldout$within))
  )
  o <- fit$obs[!is.na(fit$obs$node), ]
  truth2 <- sub(
    "^([^.]+(\\.[^.]+)?).*$",
    "\\1",
    setNames(sim$info$path, sim$info$obs)[o$obs]
  )
  top2 <- ncrp_cut(fit, 2)$obs
  top2 <- top2[!is.na(top2$node), ]
  expect_gt(adjusted_rand(top2$cut, truth2), 0.8)
})

test_that("top anchors the top level and the tree grows only below it", {
  sim <- simulate_tree(weeks = 14, per_week = 80, seed = 6)
  dt <- setNames(sim$info$date, sim$info$obs)
  truth1 <- setNames(sub("\\..*$", "", sim$info$path), sim$info$obs)
  held <- setNames(seq_len(nrow(sim$info)) %% 12 == 0, sim$info$obs)
  fit <- lineage_ncrp(
    sim$data,
    dt,
    top = truth1,
    holdout = held,
    split_merge = 5,
    sweeps = 10,
    seed = 1
  )
  expect_true(fit$params$anchored)
  o <- fit$obs[!is.na(fit$obs$node), ]
  expect_false(any(held[o$obs]))
  # one top-level node per anchored group, and every group keeps one node for
  # its whole life
  tops <- sub("\\..*$", "", o$path)
  expect_equal(adjusted_rand(tops, truth1[o$obs]), 1)
  expect_equal(length(unique(tops)), length(unique(truth1[o$obs])))
  expect_equal(o$top, unname(truth1[o$obs]))
  expect_true(
    all(is.finite(fit$heldout$ahead)) && all(is.finite(fit$heldout$within))
  )
  # below the top it still finds structure
  expect_gt(max(o$depth), 1)
  # a lineage_fit object is accepted as `top`
  flat <- lineage_fit(sim$data, dt)
  f2 <- lineage_ncrp(sim$data, dt, top = flat, sweeps = 5, seed = 2)
  o2 <- f2$obs[!is.na(f2$obs$node), ]
  expect_equal(
    adjusted_rand(
      sub("\\..*$", "", o2$path),
      flat$obs$lineage[match(o2$obs, flat$obs$obs)]
    ),
    1
  )
  # NA leaves an observation free
  part <- truth1
  part[seq(1, length(part), 5)] <- NA
  f3 <- lineage_ncrp(sim$data, dt, top = part, sweeps = 5, seed = 3)
  o3 <- f3$obs[!is.na(f3$obs$node) & !is.na(f3$obs$top), ]
  expect_equal(adjusted_rand(sub("\\..*$", "", o3$path), o3$top), 1)
})

test_that("lineage_ncrp() refuses an NA in holdout", {
  sim <- simulate_tree(weeks = 4, per_week = 20, seed = 1)
  held <- rep(FALSE, nrow(sim$info))
  held[3] <- NA
  expect_error(
    lineage_ncrp(sim$data, sim$info$date, holdout = held, sweeps = 2),
    "TRUE or FALSE"
  )
})

test_that("parse_paths() expands an alias that starts with itself only once", {
  expect_identical(
    parse_paths(c("X.1", "Y"), alias = list(X = "X.9")),
    list(c("X", "9", "1"), "Y")
  )
  expect_identical(
    parse_paths(
      "BQ.1",
      alias = list(BQ = "BE.1.1.1", BE = "BA.5.3.1", BA = "B.1.1.529")
    ),
    list(c("B", "1", "1", "529", "5", "3", "1", "1", "1", "1", "1"))
  )
})
