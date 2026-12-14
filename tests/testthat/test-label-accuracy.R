# The label-accuracy prior (`label_accuracy` in lineage_fit()) and
# label_accuracy().

sim <- simulate_lineages(
  weeks = 10,
  obs_per_week = 40,
  births = c(4, 7),
  offshoots = NULL,
  unlabelled = 0.1,
  mislabelled = 0.2,
  seed = 7
)

fit_sim <- function(label = sim$info$label, ...) {
  lineage_fit(
    sim$data,
    sim$info$date,
    label,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    ...
  )
}

test_that("label_accuracy() recovers the share of names that are right", {
  acc <- label_accuracy(sim$info$label, sim$info$lineage)
  expect_s3_class(acc, "label_accuracy")
  expect_identical(acc$own, "truth")
  expect_equal(acc$accuracy, 0.8, tolerance = 0.05)
  expect_equal(acc$pooled, sum(acc$lineages$hits) / sum(acc$lineages$n))
  expect_true(all(acc$by_name$shrunk > 0 & acc$by_name$shrunk < 1))
  # Shares of each own name's names add up to 1.
  expect_equal(
    as.vector(tapply(acc$confusion$share, acc$confusion$own, sum)),
    rep(1, length(unique(acc$confusion$own)))
  )
  expect_length(acc$prior, 1)
  expect_output(print(acc), "accuracy")
})

test_that("plurality own names work on lineage ids, and on a fit", {
  ids <- as.integer(factor(sim$info$lineage))
  a <- label_accuracy(sim$info$label, ids)
  expect_identical(a$own, "plurality")
  expect_gte(a$accuracy, 0.7)
  fit <- fit_sim()
  b <- label_accuracy(fit)
  expect_identical(b$own, "plurality")
  expect_gte(b$accuracy, 0.7)
})

test_that("per-name accuracies go into the prior with by_name", {
  acc <- label_accuracy(
    sim$info$label,
    sim$info$lineage,
    by_name = TRUE,
    min_n = 20
  )
  expect_gt(length(acc$prior), 1)
  expect_identical(sum(names(acc$prior) == ""), 1L)
  fit <- fit_sim(label_accuracy = acc)
  used <- fit$params$label_accuracy$accuracy
  named <- intersect(names(acc$prior)[-1], names(used))
  expect_equal(unname(used[named]), unname(acc$prior[named]))
})

test_that("a fit with the accuracy prior finds the lineages and is reproducible", {
  acc <- label_accuracy(sim$info$label, sim$info$lineage)
  a <- fit_sim(label_accuracy = acc)
  b <- fit_sim(label_accuracy = acc)
  expect_identical(a$obs$lineage, b$obs$lineage)
  expect_gt(adjusted_rand(a$obs$lineage, sim$info$lineage), 0.9)
  expect_equal(a$params$label_accuracy$strength, acc$strength)
  expect_identical(a$params$label_accuracy$date, a$slices$from[1])
})

test_that("an accuracy of 1 / L is the flat prior", {
  flat <- fit_sim()
  L <- length(flat$params$labels_used)
  # With p = 1 / L every name is equally likely whatever the own name:
  # Dirichlet(strength / L).
  same <- fit_sim(label_accuracy = 1 / L + 1e-12, label_strength = L * 0.5)
  expect_gt(adjusted_rand(same$obs$lineage, flat$obs$lineage), 0.99)
  # Drift does the same from far away: the accuracy is pulled to 1 / L.
  far <- fit_sim(
    label_accuracy = 0.9,
    label_strength = L * 0.5,
    label_accuracy_half_life = 1,
    label_accuracy_date = "1990-01-01"
  )
  expect_gt(adjusted_rand(far$obs$lineage, flat$obs$lineage), 0.99)
})

test_that("the prior works with bags, merges, split-merge and group_start = FALSE", {
  set.seed(3)
  bags <- lapply(sim$info$label, function(l) {
    if (is.na(l) || l == "") {
      character(0)
    } else {
      c(l, if (runif(1) < 0.3) "other source")
    }
  })
  a <- fit_sim(bags, label_accuracy = 0.8, merge = TRUE, merge_names = NULL)
  b <- fit_sim(
    label_accuracy = c(0.8, `Amber Alpha` = 0.6),
    split_merge = 5,
    group_start = FALSE,
    label_accuracy_half_life = 30
  )
  expect_gt(adjusted_rand(a$obs$lineage, sim$info$lineage), 0.85)
  expect_gt(adjusted_rand(b$obs$lineage, sim$info$lineage), 0.85)
})

test_that("bad settings are refused", {
  expect_error(fit_sim(label_accuracy = 1.2), "shares above 0")
  expect_error(fit_sim(label_accuracy = c(a = 0.8)), "one unnamed entry")
  expect_error(fit_sim(label_accuracy = c(0.8, 0.7)), "one unnamed entry")
  expect_error(fit_sim(label_strength = 5), "needs `label_accuracy`")
  expect_error(fit_sim(label_accuracy = 0.8, label_strength = -1), "positive")
  expect_error(
    fit_sim(label_accuracy = 0.8, label_accuracy_half_life = 0),
    "positive number of days"
  )
  expect_error(
    fit_sim(label_accuracy = 0.8, label_accuracy_date = "soon"),
    "one date"
  )
  expect_error(label_accuracy(sim$info$label), "`truth` is needed")
  expect_error(label_accuracy(c("a", "a"), c("a", "a")), "above 0 and below 1")
})
