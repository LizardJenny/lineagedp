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

# A lineage whose lists change only over time (three cards swapped at week 6), optionally with two builds
# played side by side (three cards each).
era_toy <- function(build_cards, seed = 1) {
  set.seed(seed)
  core <- paste0("c", 1:20)
  rows <- list()
  info <- list()
  o <- 0
  for (w in 1:12) for (i in 1:15) {
    o <- o + 1
    b <- if (runif(1) < 0.4) "B" else "A"
    era <- if (w <= 6) paste0("e0_", 1:3) else paste0("e1_", 1:3)
    builds <- if (build_cards > 0) paste0(tolower(b), seq_len(build_cards))
    cards <- setdiff(c(core, builds, era), sample(core, 2))
    rows[[o]] <- data.frame(obs = o, item = cards, count = 4)
    info[[o]] <- data.frame(obs = o, date = as.Date("2026-01-05") + 7 * (w - 1), build = b, late = w > 6)
  }
  list(data = do.call(rbind, rows), info = do.call(rbind, info))
}

test_that("the era guards stop time-only splits and keep builds", {
  x <- era_toy(0)
  grow <- function(e, y = x) lineage_tree(data.frame(obs = y$info$obs, lineage = 1L), y$data, date = y$info$date,
                                          era = e, min_size = 3, hi = 0.85, lo = 0.16)
  expect_equal(adjusted_rand(grow("none")$obs$path, x$info$late), 1)
  for (e in c("items", "coexist", "merge")) {
    t <- grow(e)
    expect_equal(length(unique(t$obs$path)), 1, info = e)
    expect_equal(t$params$era, e)
  }
  # With two builds, the unguarded tree splits by era first and cuts across the builds; the stop-rule guards
  # find the builds, and the merge does better than no guard.
  y <- era_toy(3)
  ari <- vapply(c("none", "items", "coexist", "merge"), function(e) adjusted_rand(grow(e, y)$obs$path, y$info$build), 0)
  expect_lt(ari[["none"]], 1)
  expect_equal(ari[["items"]], 1)
  expect_equal(ari[["coexist"]], 1)
  expect_gt(ari[["merge"]], ari[["none"]])
  expect_error(grow("eras"))
})

test_that("era = 'merge' folds an era offshoot into its parent and renumbers paths", {
  x <- era_toy(0)
  t <- lineage_tree(data.frame(obs = x$info$obs, lineage = 1L), x$data, date = x$info$date,
                    era = "merge", min_size = 3, hi = 0.85, lo = 0.16)
  expect_equal(nrow(t$nodes), 1)
  expect_equal(t$nodes$own, nrow(x$info))
  expect_true(all(t$obs$path == "1"))
})
