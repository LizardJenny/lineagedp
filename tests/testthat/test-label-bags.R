# Several names per observation: `label` as a list of character vectors (a bag
# of names each).

sim <- simulate_lineages(
  weeks = 10,
  obs_per_week = 30,
  births = c(4, 7),
  offshoots = NULL,
  unlabelled = 0.2,
  mislabelled = 0.1,
  seed = 5
)

fit_sim <- function(label, ...) {
  lineage_fit(
    sim$data,
    sim$info$date,
    label,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    ...
  )
}

one <- sim$info$label
as_bags <- lapply(one, function(l) if (is.na(l) || l == "") character(0) else l)

test_that("bags of one name give exactly the single-label fit", {
  a <- fit_sim(one)
  b <- fit_sim(as_bags)
  expect_identical(b$obs$lineage, a$obs$lineage)
  expect_identical(b$params$labels_used, a$params$labels_used)

  am <- fit_sim(one, merge = TRUE)
  bm <- fit_sim(as_bags, merge = TRUE)
  expect_identical(bm$obs$lineage, am$obs$lineage)
})

test_that("a second source of names is used alongside the first", {
  set.seed(1)
  n <- length(one)
  second <- ifelse(runif(n) < 0.5, paste0("alt_", sim$info$lineage), NA)
  bags <- unname(Map(
    function(a, b) {
      x <- c(a, b)
      x[!is.na(x) & x != ""]
    },
    one,
    second
  ))
  fit <- fit_sim(bags)
  expect_true(any(grepl("^alt_", fit$params$labels_used)))
  expect_true(any(grepl("|", fit$obs$label, fixed = TRUE)))
  expect_gt(adjusted_rand(fit$obs$lineage, sim$info$lineage), 0.9)
  # lineages() reads names out of the bags, never a joined "a|b" string.
  expect_false(any(grepl("|", lineages(fit)$label, fixed = TRUE)))
})

test_that("a name shared by everyone does not break the fit", {
  bags <- lapply(as_bags, function(b) c(b, "everyone"))
  fit <- fit_sim(bags)
  expect_gt(adjusted_rand(fit$obs$lineage, sim$info$lineage), 0.9)
})

test_that("rare names are dropped from bags, and a bag left empty counts as no name", {
  bags <- as_bags
  bags[[1]] <- c(bags[[1]], "rare")
  fit <- fit_sim(bags, min_label = 5)
  expect_false("rare" %in% fit$params$labels_used)
})
