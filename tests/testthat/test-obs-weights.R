# Observation (survey) weights: `obs_weights` in lineage_fit(). Weights all
# equal must give today's fit bit for bit, in every part of the sampler they
# touch.

sim <- simulate_lineages(weeks = 6, obs_per_week = 30, seed = 11)

fit_w <- function(w = NULL, ...) {
  lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    obs_weights = w,
    ...
  )
}

# A weighted fit less what weights add, to compare with an unweighted one.
drop_weights <- function(fit) {
  fit$obs$weight <- NULL
  fit$clusters$weight <- NULL
  fit$params$obs_weights <- FALSE
  fit$state$sampler$ghost_w <- NULL # merge ghosts' weights, all 1 here
  if (!is.null(fit$runs)) {
    fit$runs <- lapply(fit$runs, drop_weights)
  }
  fit
}

test_that("all weights 1, or all equal, give the unweighted fit bit for bit", {
  settings <- list(
    list(),
    list(label_weight = 0),
    list(merge = TRUE, merge_min_obs = 2),
    list(split_merge = 2),
    list(flux_detect = 0.1),
    list(label_accuracy = c(0.8), sweeps = 10, restarts = 2)
  )
  n <- nrow(sim$info)
  for (s in settings) {
    plain <- do.call(fit_w, s)
    expect_false(plain$params$obs_weights)
    expect_null(plain$obs$weight)
    ones <- do.call(fit_w, c(list(w = rep(1, n)), s))
    expect_true(ones$params$obs_weights)
    expect_identical(ones$obs$weight, rep(1, n))
    expect_identical(ones$clusters$weight, as.numeric(ones$clusters$n))
    expect_true(
      is.null(ones$state$sampler$ghost_w) ||
        all(ones$state$sampler$ghost_w == 1)
    )
    expect_identical(drop_weights(ones), plain)
    # 0.1 does not add up exactly, so this also checks that equal weights are
    # rescaled to exactly 1.
    tenths <- do.call(fit_w, c(list(w = rep(0.1, n)), s))
    expect_identical(drop_weights(tenths), plain)
  }
})

test_that("all weights 1 with a holdout give the unweighted fit", {
  held <- seq_len(nrow(sim$info)) %% 7 == 0
  plain <- fit_w(holdout = held)
  ones <- fit_w(rep(1, nrow(sim$info)), holdout = held)
  expect_identical(drop_weights(ones), plain)
})

test_that("weights are rescaled to average 1 in each slice, and only relative weights matter", {
  set.seed(5)
  w <- stats::setNames(stats::rexp(nrow(sim$info)) + 0.2, sim$info$obs)
  fit <- fit_w(w)
  means <- tapply(fit$obs$weight, fit$obs$slice, mean)
  expect_equal(as.numeric(means), rep(1, length(means)), tolerance = 1e-12)
  # Scaling a slice's weights by a constant leaves its rescaled weights
  # unchanged.
  w2 <- w * ifelse(fit$obs$slice[match(names(w), fit$obs$obs)] == 2, 7, 1)
  expect_equal(fit_w(w2)$obs$weight, fit$obs$weight, tolerance = 1e-12)
  # Weights summed per lineage and slice: the clusters table agrees with the
  # observations.
  per <- stats::aggregate(weight ~ slice + lineage, fit$obs, sum)
  both <- merge(
    fit$clusters,
    per,
    by = c("slice", "lineage"),
    suffixes = c("", "_obs")
  )
  expect_equal(both$weight, both$weight_obs, tolerance = 1e-9)
  # n stays a count.
  expect_identical(
    as.integer(fit$clusters$n),
    as.integer(table(fit$obs$slice, fit$obs$lineage)[
      cbind(
        as.character(fit$clusters$slice),
        as.character(fit$clusters$lineage)
      )
    ])
  )
})

test_that("named and unnamed weights give the same fit; extra names are ignored", {
  set.seed(6)
  w <- stats::runif(nrow(sim$info), 0.5, 2)
  named <- stats::setNames(w, sim$info$obs)
  expect_identical(fit_w(w), fit_w(named))
  expect_identical(fit_w(named), fit_w(c(named, not_an_obs = 3)))
  expect_identical(fit_w(named), fit_w(rev(named)))
})

test_that("weights change the fit, and shares and lineage sizes follow them", {
  set.seed(7)
  w <- stats::setNames(
    ifelse(sim$info$lineage == sim$info$lineage[1], 4, 1),
    sim$info$obs
  )
  fit <- fit_w(w)
  plain <- fit_w()
  expect_false(
    identical(fit$obs$lineage, plain$obs$lineage) &&
      identical(fit$slices$log_joint, plain$slices$log_joint)
  )

  sh <- lineage_shares(fit)
  manual <- tapply(
    fit$obs$weight,
    list(fit$obs$slice, fit$obs$lineage),
    sum,
    default = 0
  )
  manual <- manual / rowSums(manual)
  expect_equal(unname(sh), unname(manual), tolerance = 1e-12)
  expect_equal(unname(rowSums(sh)), rep(1, nrow(sh)), tolerance = 1e-12)

  ln <- lineages(fit)
  expect_equal(
    ln$weight,
    as.numeric(tapply(fit$obs$weight, fit$obs$lineage, sum)[as.character(
      ln$lineage
    )])
  )
  expect_null(lineages(plain)$weight)
  expect_identical(lineage_shares(plain), {
    counts <- table(
      factor(plain$obs$slice, levels = plain$slices$slice),
      plain$obs$lineage
    )
    s <- unclass(counts) / pmax(1, rowSums(counts))
    dimnames(s) <- list(
      slice = as.character(plain$slices$from),
      lineage = colnames(counts)
    )
    s
  })
})

test_that("bad weights are errors", {
  n <- nrow(sim$info)
  expect_error(fit_w(rep(1, n - 1)), "one entry per observation")
  expect_error(
    fit_w(stats::setNames(rep(1, n - 1), sim$info$obs[-1])),
    "no entry for some observations"
  )
  expect_error(fit_w(c(0, rep(1, n - 1))), "positive numbers")
  expect_error(fit_w(c(-1, rep(1, n - 1))), "positive numbers")
  expect_error(fit_w(c(NA, rep(1, n - 1))), "positive numbers")
  expect_error(fit_w(c(Inf, rep(1, n - 1))), "positive numbers")
  expect_error(fit_w(rep("1", n)), "positive numbers")
})

# lineage_update(): weights are rescaled within each slice, so a weighted fit
# continued with weighted observations is still the weighted fit of everything
# at once, bit for bit (merge ghosts included).
test_that("a weighted fit then a weighted update is the weighted fit of everything", {
  u <- simulate_lineages(
    weeks = 10,
    obs_per_week = 30,
    births = c(4, 7),
    offshoots = 5,
    seed = 4
  )
  d <- stats::setNames(as.Date(u$info$date), u$info$obs)
  lab <- stats::setNames(u$info$label, u$info$obs)
  set.seed(8)
  w <- stats::setNames(stats::rexp(length(d)) + 0.1, names(d))
  t0 <- min(d)
  part <- function(lo, hi) u$data[u$data$obs %in% names(d)[d >= lo & d < hi], ]
  tables <- c(
    "obs",
    "slices",
    "clusters",
    "heldout",
    "merges",
    "splits",
    "split_merge",
    "restarts"
  )
  cases <- list(
    list(),
    list(merge = TRUE),
    list(merge = TRUE, split_merge = 3),
    list(restarts = 2, sweeps = 10)
  )
  for (s in cases) {
    args <- c(
      list(
        label = lab,
        item_weights = u$item_weights,
        part_weights = u$part_weights
      ),
      s
    )
    full <- do.call(lineage_fit, c(list(u$data, d, obs_weights = w), args))
    fit <- do.call(
      lineage_fit,
      c(list(part(-Inf, t0 + 28), d, obs_weights = w), args)
    )
    fit <- lineage_update(
      fit,
      part(t0 + 28, t0 + 49),
      d,
      label = lab,
      obs_weights = w
    )
    fit <- lineage_update(
      fit,
      part(t0 + 49, Inf),
      d,
      label = lab,
      obs_weights = w
    )
    fit$obs <- fit$obs[match(full$obs$obs, fit$obs$obs), ]
    for (k in tables) {
      a <- full[[k]]
      b <- fit[[k]]
      if (is.data.frame(a)) {
        rownames(a) <- NULL
      }
      if (is.data.frame(b)) {
        rownames(b) <- NULL
      }
      expect_identical(b, a, label = paste0("update$", k))
    }
    expect_identical(fit$state$sampler, full$state$sampler)
  }
})

test_that("an update needs weights if the fit had them, and may add them if it had none", {
  u <- simulate_lineages(weeks = 6, obs_per_week = 30, seed = 4)
  d <- stats::setNames(as.Date(u$info$date), u$info$obs)
  w <- stats::setNames(rep(c(0.5, 2), length.out = length(d)), names(d))
  early <- u$data[u$data$obs %in% names(d)[d < min(d) + 21], ]
  late <- u$data[!u$data$obs %in% early$obs, ]
  weighted <- lineage_fit(early, d, obs_weights = w)
  expect_error(lineage_update(weighted, late, d), "give `obs_weights`")

  # Weights from the update on: the same as one fit whose earlier observations
  # weigh 1.
  w1 <- w
  w1[names(d) %in% early$obs] <- 1
  full <- lineage_fit(u$data, d, obs_weights = w1, merge = TRUE)
  fit <- lineage_update(
    lineage_fit(early, d, merge = TRUE),
    late,
    d,
    obs_weights = w
  )
  fit$obs <- fit$obs[match(full$obs$obs, fit$obs$obs), ]
  rownames(fit$obs) <- rownames(full$obs) <- NULL
  rownames(fit$clusters) <- rownames(full$clusters) <- NULL
  expect_identical(fit$obs, full$obs)
  expect_identical(fit$clusters, full$clusters)
  expect_identical(fit$slices, full$slices)
  expect_true(fit$params$obs_weights)
})

test_that("lineage_outcomes() uses the fit's weights unless given others", {
  set.seed(9)
  w <- stats::setNames(stats::runif(nrow(sim$info), 0.3, 3), sim$info$obs)
  fit <- fit_w(w)
  plain <- fit_w()
  y <- stats::rbinom(nrow(sim$info), 1, 0.5)
  vote <- sample(c("A", "B"), nrow(sim$info), replace = TRUE)
  for (out in list(y, vote)) {
    for (by in c("slice", "lineage")) {
      expect_identical(
        lineage_outcomes(fit, out, by = by),
        lineage_outcomes(fit, out, weights = fit$obs$weight, by = by)
      )
      expect_identical(
        lineage_outcomes(fit, out, weights = 1, by = by),
        lineage_outcomes(fit, out, weights = rep(1, nrow(fit$obs)), by = by)
      )
      # Without obs_weights in the fit, nothing changes.
      expect_identical(
        lineage_outcomes(plain, out, by = by),
        lineage_outcomes(plain, out, weights = rep(1, nrow(plain$obs)), by = by)
      )
    }
  }
  weighted <- lineage_outcomes(fit, y, by = "lineage")
  counted <- lineage_outcomes(fit, y, weights = 1, by = "lineage")
  expect_false(isTRUE(all.equal(weighted$estimate, counted$estimate)))
  expect_equal(
    weighted$weight,
    as.numeric(tapply(fit$obs$weight, fit$obs$lineage, sum)[as.character(
      weighted$lineage
    )])
  )
})

test_that("the flow view draws summed weights, and is unchanged without weights", {
  set.seed(10)
  w <- stats::setNames(stats::runif(nrow(sim$info), 0.3, 3), sim$info$obs)
  fit <- fit_w(w)
  fl <- flow_table(fit, sim$data, top = 3, min_n = 1)
  expect_identical(fl$ylab, "Weighted observations")
  # Each slice's bands stack up to its summed weights.
  tops <- tapply(fl$bands$ymax, fl$bands$slice, max)
  expect_equal(
    as.numeric(tops),
    as.numeric(tapply(
      fit$obs$weight,
      factor(fit$obs$slice, levels = seq_len(nrow(fit$slices))),
      sum,
      default = 0
    )),
    tolerance = 1e-9
  )
  # The top lineages are the heaviest (among those with at least min_n
  # observations).
  heavy <- names(sort(
    tapply(fit$obs$weight, fit$obs$lineage, sum),
    decreasing = TRUE
  ))[1:3]
  expect_setequal(stats::na.omit(fl$groups$lineage), as.integer(heavy))

  # All weights 1: the same bands as the unweighted fit.
  plain <- fit_w()
  ones <- fit_w(rep(1, nrow(sim$info)))
  a <- flow_table(plain, sim$data, top = 4, min_n = 2)
  b <- flow_table(ones, sim$data, top = 4, min_n = 2)
  expect_identical(a$ylab, "Observations")
  b$ylab <- a$ylab
  expect_equal(b, a)
  expect_identical(a$bands$n, as.numeric(a$bands$n))
})
