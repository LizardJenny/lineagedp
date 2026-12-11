# nested_truth() is defined in test-tree.R; testthat sources test files in one environment per file, so redefine it here.
consensus_truth <- function(n = 1200, seed = 2) {
  set.seed(seed)
  own <- list(r = character(), `1` = c("a1", "a2", "a3"), `2` = c("b1", "b2", "b3"),
              `1.1` = c("a1", "a2", "a3", "c1", "c2", "c3"), `1.2` = c("a1", "a2", "a3", "d1", "d2", "d3"))
  start <- c(r = 0, `1` = 21, `2` = 21, `1.1` = 42, `1.2` = 42)
  day <- sort(sample(0:83, n, TRUE))
  truth <- vapply(day, function(d) { ok <- names(start)[start <= d]; ok[sample.int(length(ok), 1)] }, "")
  core <- paste0("k", 1:20)
  rows <- lapply(seq_len(n), function(i) {
    items <- c(core[stats::runif(20) < 0.95], own[[truth[i]]][stats::runif(length(own[[truth[i]]])) < 0.97],
               paste0("n", sample(200, 3)))
    data.frame(obs = sprintf("o%04d", i), item = items, count = 1)
  })
  list(data = do.call(rbind, rows), truth = truth,
       fit = data.frame(obs = sprintf("o%04d", seq_len(n)), lineage = 1L, date = as.Date("2024-01-01") + day))
}

test_that("tree_consensus() of identical trees returns their tree", {
  s <- consensus_truth()
  tree <- lineage_tree(s$fit, s$data, evidence = 1)
  cons <- tree_consensus(list(tree, tree))
  expect_s3_class(cons, "tree_consensus")
  expect_equal(cons$runs, 2)
  expect_equal(adjusted_rand(cons$obs$path, tree$obs$path), 1)
  expect_equal(max(cons$obs$depth), 2)
})

test_that("tree_consensus() recovers the nested truth across seeds", {
  s <- consensus_truth()
  trees <- lapply(1:3, function(k) lineage_tree(s$fit, s$data, evidence = 1, seed = k))
  cons <- tree_consensus(trees)
  expect_equal(adjusted_rand(s$truth, cons$obs$path), 1, tolerance = 0.02)
  expect_equal(cons$obs$obs, trees[[1]]$obs$obs)
  cut1 <- tree_cut(cons, 1)
  expect_equal(nrow(cut1), nrow(s$fit))
  expect_equal(length(unique(cut1$group)), 3)
  expect_equal(unique(tree_cut(cons, 0)$group), "1")
})

test_that("tree_consensus() keeps disagreements together and drops small groups", {
  # Two runs that cut the same 40 observations two different ways.
  fit <- data.frame(obs = sprintf("o%02d", 1:40), lineage = 1L, date = as.Date("2024-01-01"))
  mk <- function(path) structure(list(obs = data.frame(obs = fit$obs, lineage = 1L, depth = 1L, path = path),
                                      params = list(min_size = 5, signature = 1, hi = 0.9, lo = 0.1)), class = "lineage_tree")
  a <- mk(rep(c("1.1", "1.2"), each = 20))
  b <- mk(rep(c("1.1", "1.2"), times = 20))
  # cut 0.6: a pair together in only one of the two runs is not kept together, so the consensus is the four groups both runs agree on.
  both <- tree_consensus(list(a, b), cut = 0.6)
  expect_equal(adjusted_rand(both$obs$path, paste(a$obs$path, b$obs$path)), 1)
  expect_equal(as.vector(table(both$obs$path)), rep(10, 4))
  # Agreement beats noise: with three runs, the two that agree win.
  cons <- tree_consensus(list(a, a, b))
  expect_equal(adjusted_rand(cons$obs$path, a$obs$path), 1)
  # A group under min_size stays with its parent.
  small <- mk(c(rep("1.1", 36), rep("1.2", 4)))
  expect_true(all(tree_consensus(list(small, small))$obs$path == "1"))
})

test_that("tree_consensus() checks its arguments", {
  s <- consensus_truth(n = 300)
  tree <- lineage_tree(s$fit, s$data, evidence = 1, max_depth = 1)
  expect_error(tree_consensus(list(tree)), "two or more")
  expect_error(tree_consensus(list(tree, tree), cut = 1), "`cut`")
  other <- tree
  other$obs$lineage[1] <- 2L
  expect_error(tree_consensus(list(tree, other)), "same fit")
})

test_that("tree_consensus() does not depend on the order of observations or of runs", {
  set.seed(4)
  n <- 300
  ids <- sprintf("o%03d", seq_len(n))
  lineage <- sample(2, n, TRUE)
  truth <- paste(lineage, sample(1:3, n, TRUE), sample(1:2, n, TRUE), sep = ".")
  trees <- lapply(1:5, function(r) {
    p <- truth
    flip <- runif(n) < 0.25
    p[flip] <- paste(lineage[flip], sample(1:3, sum(flip), TRUE), sep = ".")
    structure(list(obs = data.frame(obs = ids, lineage = lineage, path = p, stringsAsFactors = FALSE),
                   params = list(min_size = 5)), class = "lineage_tree")
  })
  a <- tree_consensus(trees)
  shuffled <- rev(trees)
  shuffled[[1]]$obs <- shuffled[[1]]$obs[sample(n), ]
  b <- tree_consensus(shuffled)
  expect_identical(b$obs$path[match(a$obs$obs, b$obs$obs)], a$obs$path)
  expect_identical(b$obs$obs, shuffled[[1]]$obs$obs)  # laid out in the first tree's order
  expect_gt(length(unique(a$obs$path)), 2)
})

test_that("tree_consensus() keeps lists that most runs leave at a node with the node when trees use hybrid", {
  mk <- function(path, hybrid) structure(list(obs = data.frame(obs = sprintf("o%02d", seq_along(path)), lineage = 1L,
                                                               path = path, stringsAsFactors = FALSE),
                                              params = list(min_size = 3, hybrid = hybrid)), class = "lineage_tree")
  # 8 lists in child A, 8 in child B, 4 hybrids that each run leaves at the lineage (once in a child).
  base <- c(rep("1.1", 8), rep("1.2", 8), rep("1", 4))
  runs <- lapply(1:5, function(r) { p <- base; p[16 + ((r - 1) %% 4) + 1] <- "1.1"; p })
  cons <- tree_consensus(lapply(runs, mk, hybrid = 0.9))
  expect_true(cons$params$hybrid)
  expect_equal(cons$obs$path, c(rep("1.1", 8), rep("1.2", 8), rep("1", 4)))
  # Without the option the hybrids are clustered like the rest, and most form a child.
  plain <- tree_consensus(lapply(runs, mk, hybrid = NULL))
  expect_false(plain$params$hybrid)
  expect_gte(sum(plain$obs$depth[17:20] == 1), 3)
  expect_equal(tree_consensus(lapply(runs, mk, hybrid = NULL), hybrid = TRUE)$obs$path, cons$obs$path)
})
