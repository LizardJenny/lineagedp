# lineage_outcomes(): summaries of an outcome by lineage, checked against direct
# computation, and its plots.

sim_o <- simulate_lineages(weeks = 8, obs_per_week = 40, seed = 2)
fit_o <- lineage_fit(
  sim_o$data,
  sim_o$info$date,
  sim_o$info$label,
  holdout = seq_len(nrow(sim_o$info)) %% 10 == 0
)
n_o <- nrow(fit_o$obs)
set.seed(3)
won_o <- stats::rbinom(n_o, 1, 0.5)
w_o <- stats::runif(n_o, 0.5, 2)
fitted_o <- !is.na(fit_o$obs$lineage)

draws_o <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  force(expr)
}

test_that("a 0/1 outcome by slice is each lineage's rate in each slice", {
  out <- lineage_outcomes(fit_o, won_o)
  expect_s3_class(out, "lineage_outcomes")
  expect_named(
    out,
    c(
      "slice",
      "from",
      "lineage",
      "label",
      "n",
      "weight",
      "n_eff",
      "estimate",
      "lower",
      "upper"
    )
  )
  expect_equal(attr(out, "type"), "rate")

  # Every fitted observation is counted once; held-out ones not at all.
  expect_equal(sum(out$n), sum(fitted_o))
  expect_equal(out$from, fit_o$slices$from[out$slice])

  key <- paste(fit_o$obs$lineage, fit_o$obs$slice)[fitted_o]
  direct <- tapply(won_o[fitted_o], key, mean)
  expect_equal(out$estimate, as.vector(direct[paste(out$lineage, out$slice)]))
  expect_equal(out$n_eff, out$n)
  expect_true(all(out$lower <= out$estimate & out$estimate <= out$upper))
  expect_true(all(out$lower >= 0 & out$upper <= 1))

  # Biggest lineage first.
  expect_equal(
    unique(out$lineage),
    lineages(fit_o)$lineage[lineages(fit_o)$lineage %in% out$lineage]
  )

  overall <- attr(out, "overall")
  direct_all <- tapply(won_o[fitted_o], fit_o$obs$slice[fitted_o], mean)
  expect_equal(
    overall$estimate,
    as.vector(direct_all[as.character(overall$slice)])
  )
})

test_that("logical and 0/1 outcomes agree, and the Wilson interval matches by hand", {
  a <- lineage_outcomes(fit_o, won_o, by = "lineage")
  b <- lineage_outcomes(fit_o, won_o == 1, by = "lineage")
  expect_equal(as.data.frame(a), as.data.frame(b))
  expect_named(
    a,
    c("lineage", "label", "n", "weight", "n_eff", "estimate", "lower", "upper")
  )

  r <- a[1, ]
  z <- stats::qnorm(0.975)
  centre <- (r$estimate + z^2 / (2 * r$n)) / (1 + z^2 / r$n)
  half <- z *
    sqrt(r$estimate * (1 - r$estimate) / r$n + z^2 / (4 * r$n^2)) /
    (1 + z^2 / r$n)
  expect_equal(c(r$lower, r$upper), c(centre - half, centre + half))
})

test_that("weights give weighted rates and a smaller effective sample", {
  out <- lineage_outcomes(fit_o, won_o, weights = w_o, by = "lineage")
  l <- out$lineage[1]
  i <- which(fit_o$obs$lineage == l)
  expect_equal(out$estimate[1], sum(w_o[i] * won_o[i]) / sum(w_o[i]))
  expect_equal(out$weight[1], sum(w_o[i]))
  expect_equal(out$n_eff[1], sum(w_o[i])^2 / sum(w_o[i]^2))
  expect_true(all(out$n_eff < out$n))

  # Equal weights change nothing.
  same <- lineage_outcomes(fit_o, won_o, weights = rep(3, n_o), by = "lineage")
  plain <- lineage_outcomes(fit_o, won_o, by = "lineage")
  expect_equal(same$estimate, plain$estimate)
  expect_equal(same$lower, plain$lower)

  # Weight 0 leaves an observation out, like NA.
  w0 <- rep(1, n_o)
  w0[1:20] <- 0
  y_na <- won_o
  y_na[1:20] <- NA
  expect_equal(
    as.data.frame(lineage_outcomes(fit_o, won_o, weights = w0)),
    as.data.frame(lineage_outcomes(fit_o, y_na))
  )
})

test_that("a numeric outcome gives weighted means with a t interval", {
  share <- stats::runif(n_o)
  games <- sample(1:10, n_o, replace = TRUE)
  out <- lineage_outcomes(fit_o, share, by = "lineage")
  expect_equal(attr(out, "type"), "mean")
  i <- which(fit_o$obs$lineage == out$lineage[1])
  y <- share[i]
  half <- stats::qt(0.975, length(y) - 1) * stats::sd(y) / sqrt(length(y))
  expect_equal(out$estimate[1], mean(y))
  expect_equal(out$upper[1] - out$estimate[1], half)

  # Win share weighted by games played is total wins over total games.
  wins <- round(share * games)
  by_games <- lineage_outcomes(
    fit_o,
    wins / games,
    weights = games,
    by = "lineage"
  )
  expect_equal(by_games$estimate[1], sum(wins[i]) / sum(games[i]))
  expect_true(all(by_games$lower >= 0 & by_games$upper <= 1, na.rm = TRUE))
})

test_that("a choice gives one share per category, summing to 1 in each cell", {
  vote <- factor(
    sample(c("left", "right", "none"), n_o, replace = TRUE),
    levels = c("left", "right", "none", "spoilt")
  )
  out <- lineage_outcomes(fit_o, vote, weights = w_o)
  expect_equal(attr(out, "type"), "choice")
  expect_true("category" %in% names(out))
  # Every level appears in every cell, unused ones included, in the factor's
  # order.
  cells <- unique(out[, c("lineage", "slice")])
  expect_equal(nrow(out), nrow(cells) * 4)
  expect_equal(out$category[1:4], levels(vote))
  expect_equal(out$estimate[out$category == "spoilt"], rep(0, nrow(cells)))
  sums <- tapply(out$estimate, paste(out$lineage, out$slice), sum)
  expect_equal(as.vector(sums), rep(1, length(sums)))

  i <- which(
    fit_o$obs$lineage == out$lineage[1] & fit_o$obs$slice == out$slice[1]
  )
  expect_equal(out$estimate[2], sum(w_o[i][vote[i] == "right"]) / sum(w_o[i]))

  # Text gives sorted categories.
  txt <- lineage_outcomes(fit_o, as.character(vote), by = "lineage")
  expect_equal(unique(txt$category), c("left", "none", "right"))
})

test_that("outcomes can be named by observation id, and min_n drops small cells", {
  named <- stats::setNames(won_o, fit_o$obs$obs)
  shuffled <- named[sample(n_o)]
  expect_equal(
    as.data.frame(lineage_outcomes(fit_o, shuffled)),
    as.data.frame(lineage_outcomes(fit_o, won_o))
  )

  big <- lineage_outcomes(fit_o, won_o, min_n = 10)
  expect_true(all(big$n >= 10))
  expect_true(nrow(big) < nrow(lineage_outcomes(fit_o, won_o)))
})

test_that("bad input stops with a clear message", {
  expect_error(lineage_outcomes(fit_o, won_o[-1]), "one entry per observation")
  expect_error(lineage_outcomes(fit_o, won_o, weights = -w_o), "non-negative")
  expect_error(
    lineage_outcomes(fit_o, won_o, weights = rep(NA_real_, n_o)),
    "non-negative"
  )
  expect_error(lineage_outcomes(fit_o, rep(NA, n_o)), "no fitted observation")
  expect_error(lineage_outcomes(fit_o, as.list(won_o)), "logical, numeric")
  expect_error(lineage_outcomes(fit_o, won_o, level = 95), "`level`")
  expect_error(lineage_outcomes(fit_o, won_o, min_n = 0), "`min_n`")
})

test_that("the plots draw for every kind of outcome", {
  vote <- sample(c("a", "b", "c"), n_o, replace = TRUE)
  share <- stats::runif(n_o)
  for (by in c("slice", "lineage")) {
    for (y in list(won_o, share, vote)) {
      out <- lineage_outcomes(fit_o, y, weights = w_o, by = by, min_n = 3)
      expect_invisible(draws_o(plot(out, top = 3)))
    }
  }
  out <- lineage_outcomes(fit_o, vote, min_n = 3)
  expect_silent(draws_o(plot(
    out,
    categories = "b",
    lineages = out$lineage[1],
    intervals = FALSE,
    overall = FALSE
  )))
  expect_error(plot(out, categories = "z"), "categories")
  expect_error(plot(out, lineages = -1), "none of `lineages`")

  skip_if_not_installed("ggplot2")
  for (by in c("slice", "lineage")) {
    for (y in list(won_o, vote)) {
      p <- ggplot2::autoplot(
        lineage_outcomes(fit_o, y, by = by, min_n = 3),
        top = 3
      )
      expect_s3_class(p, "ggplot")
      expect_silent(ggplot2::ggplot_build(p))
    }
  }
})
