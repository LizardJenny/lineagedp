# lineage_tree(): a nested truth that emerges over time. The root holds a core; branches 1 and 2 add three
# items each from day 21; 1.1 and 1.2 add three more on top of branch 1's from day 42.
nested_truth <- function(n = 1200, seed = 2) {
  set.seed(seed)
  own <- list(r = character(), `1` = c("a1", "a2", "a3"), `2` = c("b1", "b2", "b3"),
              `1.1` = c("a1", "a2", "a3", "c1", "c2", "c3"), `1.2` = c("a1", "a2", "a3", "d1", "d2", "d3"))
  start <- c(r = 0, `1` = 21, `2` = 21, `1.1` = 42, `1.2` = 42)
  day <- sort(sample(0:83, n, TRUE))
  truth <- vapply(day, function(d) {
    ok <- names(start)[start <= d]
    ok[sample.int(length(ok), 1)]
  }, "")
  core <- paste0("k", 1:20)
  rows <- lapply(seq_len(n), function(i) {
    items <- c(core[stats::runif(20) < 0.95], own[[truth[i]]][stats::runif(length(own[[truth[i]]])) < 0.97],
               paste0("n", sample(200, 3)))
    data.frame(obs = sprintf("o%04d", i), item = items, count = 1)
  })
  list(data = do.call(rbind, rows), truth = truth,
       fit = data.frame(obs = sprintf("o%04d", seq_len(n)), lineage = 1L,
                        date = as.Date("2024-01-01") + day))
}

test_that("lineage_tree() recovers a two-level nested truth", {
  s <- nested_truth()
  tree <- lineage_tree(s$fit, s$data, evidence = 1)
  expect_s3_class(tree, "lineage_tree")
  expect_equal(max(tree$nodes$depth), 2)
  expect_equal(nrow(tree$nodes), 5)
  # Every true group maps onto one node, and every node onto one true group.
  tab <- table(s$truth, tree$obs$path)
  expect_gt(sum(apply(tab, 1, max)) / sum(tab), 0.99)
  expect_gt(sum(apply(tab, 2, max)) / sum(tab), 0.99)
  expect_equal(adjusted_rand(s$truth, tree$obs$path), 1, tolerance = 0.02)
  # Signature items name the true defining items.
  sig <- tree$nodes$signature[tree$nodes$depth == 2]
  expect_true(all(vapply(sig, function(d) all(substr(d$item, 1, 1) %in% c("c", "d")), TRUE)))
  # Node bookkeeping adds up.
  expect_equal(sum(tree$nodes$own), nrow(s$fit))
  expect_equal(tree$nodes$n[1], nrow(s$fit))
})

test_that("tree_cut() truncates paths", {
  s <- nested_truth()
  tree <- lineage_tree(s$fit, s$data, evidence = 1)
  top <- tree_cut(tree, 0)
  expect_equal(unique(top$group), "1")
  one <- tree_cut(tree, 1)
  expect_true(all(lengths(strsplit(one$group, ".", fixed = TRUE)) <= 2))
  expect_equal(tree_cut(tree, Inf)$group, tree$obs$path)
  # At depth 1, branch 1 and its two sublineages are one group.
  family <- one$group[s$truth %in% c("1", "1.1", "1.2")]
  expect_gt(max(table(family)) / length(family), 0.99)
})

test_that("the stop rule holds back splits the ungated tree makes", {
  s <- nested_truth()
  gated <- lineage_tree(s$fit, s$data, evidence = 1)
  ungated <- lineage_tree(s$fit, s$data, evidence = 1, gate = FALSE)
  expect_gt(nrow(ungated$nodes), nrow(gated$nodes))
  expect_true(all(lengths(ungated$nodes$signature) == 3))
})

test_that("max_depth = 1 without the gate gives lineage_variants()' split at depth 1", {
  s <- nested_truth()
  v <- lineage_variants(s$fit, s$data, evidence = 1)
  tree <- lineage_tree(s$fit, s$data, evidence = 1, gate = FALSE, max_depth = 1, max_rounds = 1)
  expect_equal(adjusted_rand(v$obs$variant, tree$obs$path), 1)
})

test_that("small lineages and max_depth stop the tree", {
  s <- nested_truth(n = 300)
  tree <- lineage_tree(s$fit, s$data, evidence = 1, min_n = 1000)
  expect_equal(tree$nodes$status, "small")
  tree <- lineage_tree(s$fit, s$data, evidence = 1, max_depth = 0)
  expect_equal(tree$nodes$status, "max_depth")
})

test_that("lineage_tree() checks its arguments", {
  s <- nested_truth(n = 100)
  expect_error(lineage_tree(s$fit, s$data, hi = 2), "`hi`")
  expect_error(lineage_tree(s$fit, s$data, gate = NA), "`gate`")
  expect_error(lineage_tree(s$fit, s$data, alpha = 0), "`alpha`")
})

test_that("held-out observations are placed and scored, and lineage_tune() tunes trees", {
  s <- nested_truth()
  held <- stats::setNames(seq_len(nrow(s$fit)) %% 5 == 0, s$fit$obs)
  tree <- lineage_tree(s$fit, s$data, evidence = 1, holdout = held)
  expect_equal(nrow(tree$heldout), sum(held))
  expect_true(all(is.finite(tree$heldout$score)))
  expect_equal(sum(tree$nodes$own), sum(!held))
  # Held-out genomes land in their true group, and the tree predicts them better than the lineage alone.
  expect_gt(adjusted_rand(s$truth[held], tree$obs$path[held]), 0.85)
  flat <- lineage_tree(s$fit, s$data, evidence = 1, holdout = held, max_depth = 0)
  expect_gt(mean(tree$heldout$score), mean(flat$heldout$score))

  space <- list(evidence = c(0.35, 1), signature = c(1, 2))
  tune <- lineage_tune(s$data, model = "tree", fit = s$fit, space = space, search = "grid", seeds = 1:2)
  expect_s3_class(tune, "lineage_tune")
  expect_true(all(c("heldout", "stability", "nodes") %in% names(tune$results)))
  expect_equal(tune$recommended$evidence, 1)
})

test_that("a lineage whose observations are all held out leaves them unplaced", {
  s <- nested_truth(n = 400)
  fit <- s$fit
  fit$lineage[1:3] <- 2L                       # a tiny second lineage, all held out
  held <- stats::setNames(seq_len(nrow(fit)) %% 5 == 0, fit$obs)
  held[1:3] <- TRUE
  tree <- lineage_tree(fit, s$data, evidence = 1, holdout = held)
  h <- tree$heldout[match(fit$obs[1:3], tree$heldout$obs), ]
  expect_true(all(is.na(h$node)) && all(is.na(h$score)))
  expect_true(all(is.finite(tree$heldout$score[!tree$heldout$obs %in% fit$obs[1:3]])))
})

test_that("lineage_tune() can split one lineage fit per seed and score stability across the fits", {
  s <- nested_truth()
  fit2 <- s$fit
  fit2$lineage <- fit2$lineage + 10L            # the same lineages under other ids, as a refit would give
  space <- list(evidence = c(0.35, 1))
  one <- lineage_tune(s$data, model = "tree", fit = s$fit, space = space, search = "grid", seeds = 1:2)
  two <- lineage_tune(s$data, model = "tree", fit = list(s$fit, fit2), space = space, search = "grid", seeds = 1:2)
  expect_true(all(is.finite(two$results$stability)))
  expect_true(all(two$results$stability <= 1))
  # Held-out scores don't depend on the lineage ids.
  expect_equal(two$results$heldout, one$results$heldout)
  expect_error(lineage_tune(s$data, model = "tree", fit = list(s$fit, fit2, s$fit), space = space, seeds = 1:2),
               "one per seed")
})

# Hybrids of branches 1 and 2: the core plus a random half of the items of each branch.
with_hybrids <- function(n_hybrid = 60, seed = 9) {
  s <- nested_truth()
  set.seed(seed)
  hy <- lapply(seq_len(n_hybrid), function(i) {
    data.frame(obs = sprintf("h%03d", i), count = 1,
               item = c(paste0("k", 1:20)[stats::runif(20) < 0.95],
                        c("a1", "a2", "a3", "b1", "b2", "b3")[stats::runif(6) < 0.5], paste0("n", sample(200, 3))))
  })
  list(data = rbind(s$data, do.call(rbind, hy)),
       fit = rbind(s$fit, data.frame(obs = sprintf("h%03d", seq_len(n_hybrid)), lineage = 1L,
                                     date = as.Date("2024-01-01") + sample(21:83, n_hybrid, TRUE))),
       truth = c(s$truth, rep("hybrid", n_hybrid)))
}

test_that("lineage_tree(hybrid = ) is off by default and keeps lists between branches with the node", {
  s <- with_hybrids()
  off <- lineage_tree(s$fit, s$data, evidence = 1)
  expect_null(off$params$hybrid)
  expect_false("core" %in% names(off$nodes))
  # hybrid = 0: the node's own lists become an explicit core child and nothing stays with an inner node.
  zero <- lineage_tree(s$fit, s$data, evidence = 1, hybrid = 0)
  expect_equal(sum(zero$nodes$core), sum(off$nodes$children > 0))
  inner <- function(tr) tr$obs$node %in% tr$nodes$node[tr$nodes$children > 0]
  expect_equal(sum(inner(zero)), 0)
  expect_equal(nrow(zero$nodes), nrow(off$nodes) + sum(off$nodes$children > 0))
  # Same groups as without the option: only the paths change.
  expect_equal(adjusted_rand(off$obs$path, zero$obs$path), 1)
  # A high threshold keeps hybrids with the node, and few of the pure lists.
  high <- lineage_tree(s$fit, s$data, evidence = 1, hybrid = 0.99)
  stays <- inner(high)
  expect_gt(mean(stays[s$truth == "hybrid"]), 0.3)
  expect_lt(mean(stays[s$truth != "hybrid"]), 0.03)
  expect_equal(high$nodes$own[high$nodes$children > 0], as.integer(tapply(stays, high$obs$node, sum)[
    as.character(high$nodes$node[high$nodes$children > 0])]))
  # More lists stay as the threshold rises.
  mid <- lineage_tree(s$fit, s$data, evidence = 1, hybrid = 0.9)
  expect_lte(sum(inner(mid)), sum(stays))
  # Core children are leaves.
  expect_true(all(high$nodes$children[high$nodes$core] == 0))
  expect_error(lineage_tree(s$fit, s$data, hybrid = 2), "hybrid")
})

test_that("lineage_tree(hybrid = ) places and scores held-out lists", {
  s <- with_hybrids()
  ho <- rep(c(TRUE, FALSE, FALSE, FALSE), length.out = nrow(s$fit))
  tr <- lineage_tree(s$fit, s$data, evidence = 1, hybrid = 0.95, holdout = ho)
  expect_equal(nrow(tr$heldout), sum(ho))
  expect_true(all(is.finite(tr$heldout$score)))
})
