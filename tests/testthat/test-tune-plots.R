# Per-seed scores of lineage_tune(), the new views of a tuning run, refits,
# side-by-side views and the label map.

sim_t <- simulate_lineages(
  weeks = 8,
  obs_per_week = 25,
  births = 5,
  offshoots = NULL,
  seed = 2
)
tuned_t <- lineage_tune(
  sim_t$data,
  sim_t$info$date,
  sim_t$info$label,
  item_weights = sim_t$item_weights,
  part_weights = sim_t$part_weights,
  n = 5,
  seeds = 1:3
)

draws_t <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  force(expr)
}

test_that("per-seed scores average to the results", {
  b <- tuned_t$by_seed
  expect_named(b, c("config", "seed", "criterion", "value"))
  expect_equal(nrow(b), nrow(tuned_t$results) * 3 * length(tuned_t$criteria))
  for (k in names(tuned_t$criteria)) {
    means <- tapply(b$value[b$criterion == k], b$config[b$criterion == k], mean)
    expect_equal(
      as.vector(means[as.character(tuned_t$results$config)]),
      tuned_t$results[[k]]
    )
  }
})

test_that("per-seed held-out scores are each seed's own fit", {
  hold <- seq_len(nrow(sim_t$info)) %% 4 == 0
  tuned <- lineage_tune(
    sim_t$data,
    sim_t$info$date,
    sim_t$info$label,
    item_weights = sim_t$item_weights,
    part_weights = sim_t$part_weights,
    space = list(carry = 100),
    search = "grid",
    holdout = hold,
    seeds = 1:2
  )
  f2 <- lineage_fit(
    sim_t$data,
    sim_t$info$date,
    sim_t$info$label,
    item_weights = sim_t$item_weights,
    part_weights = sim_t$part_weights,
    carry = 100,
    holdout = hold,
    seed = 2
  )
  b <- tuned$by_seed
  expect_equal(
    b$value[b$config == 1 & b$seed == 2 & b$criterion == "heldout"],
    mean(f2$heldout$ahead)
  )
})

test_that("every view of a tuning run draws", {
  for (type in c(
    "settings",
    "criteria",
    "pairs",
    "count",
    "heatmap",
    "seeds"
  )) {
    expect_identical(draws_t(plot(tuned_t, type = type)), tuned_t)
  }
  expect_identical(
    draws_t(plot(
      tuned_t,
      type = "heatmap",
      settings = c("carry", "beta"),
      criterion = "stability",
      bins = 3
    )),
    tuned_t
  )
  expect_error(
    plot(tuned_t, type = "heatmap", settings = "carry"),
    "two tuned settings"
  )
  one <- lineage_tune(
    sim_t$data,
    sim_t$info$date,
    space = list(carry = c(100, 500)),
    search = "grid",
    criteria = "stability",
    seeds = 1:2
  )
  expect_error(plot(one, type = "pairs"), "two or more criteria")
  expect_identical(
    draws_t(plot(one, type = "heatmap", settings = c("carry", "carry"))),
    one
  )
})

test_that("refits give the current and recommended settings, and compare side by side", {
  fits <- tune_refit(tuned_t, sim_t$data, sim_t$info$date, sim_t$info$label)
  expect_named(fits, c("current", "recommended"))
  expect_equal(fits$current$params$carry, 500)
  expect_equal(
    fits$recommended$params$carry,
    tuned_t$results$carry[tuned_t$best]
  )
  expect_equal(fits$recommended$params$beta, tuned_t$results$beta[tuned_t$best])

  for (type in c("shares", "timeline", "crosstab")) {
    expect_identical(draws_t(plot_compare(fits, type)), fits)
  }
  expect_identical(
    draws_t(plot_compare(fits, "clusters", data = sim_t$data)),
    fits
  )
  expect_error(plot_compare(fits[1]), "length")
})

test_that("the label table counts lineages against labels", {
  fit <- lineage_fit(sim_t$data, sim_t$info$date, sim_t$info$label)
  tab <- label_table(fit)
  labelled <- !is.na(fit$obs$label) & fit$obs$label != ""
  expect_equal(sum(tab), sum(labelled))
  truth <- label_table(fit, labels = sim_t$info$lineage)
  expect_equal(sum(truth), nrow(sim_t$info))
  expect_setequal(colnames(truth), unique(sim_t$info$lineage))
  expect_identical(draws_t(plot(fit, "labels")), fit)
  expect_identical(
    draws_t(plot_labels(fit, labels = sim_t$info$lineage, top_labels = 3)),
    fit
  )
  expect_error(
    plot_labels(lineage_fit(sim_t$data, sim_t$info$date)),
    "no observation has a label"
  )
})
