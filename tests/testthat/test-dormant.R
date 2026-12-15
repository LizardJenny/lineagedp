# dormant_half_life: the carry of a lineage that has gone without observations
# fades with the time since it was last seen.

# A panel in which lineage 1 goes silent for `gap` weeks and comes back with a
# share `change` of its items swapped for new ones; lineages 2 and 3 run
# throughout.
dormant_panel <- function(gap = 5, change = 0.4, weeks = 16, per = 20,
                          seed = 1) {
  set.seed(seed)
  V <- 300
  prof <- function(s) {
    p <- numeric(V)
    p[s] <- stats::rgamma(length(s), 1.5)
    p / sum(p)
  }
  sup <- list(1:25, 101:125, 201:225)
  after <- c(
    sample(sup[[1]], round(25 * (1 - change))),
    sample(26:100, round(25 * change))
  )
  P <- lapply(sup, prof)
  P1b <- prof(after)
  silent <- 5 + seq_len(gap)
  rows <- list()
  info <- list()
  id <- 0
  for (t in seq_len(weeks)) {
    who <- rep(1:3, each = per)
    if (t %in% silent) who <- who[who != 1]
    for (k in who) {
      id <- id + 1
      p <- if (k == 1 && t > max(silent)) P1b else P[[k]]
      x <- stats::rmultinom(1, 30, 0.95 * p + 0.05 / V)[, 1]
      nz <- which(x > 0)
      o <- sprintf("o%05d", id)
      rows[[id]] <- data.frame(obs = o, item = sprintf("i%03d", nz),
                               count = x[nz])
      info[[id]] <- data.frame(obs = o, week = t, truth = k)
    }
  }
  info <- do.call(rbind, info)
  list(
    data = do.call(rbind, rows),
    date = stats::setNames(as.Date("2030-01-07") + 7 * (info$week - 1),
                           info$obs),
    info = info,
    silent = silent
  )
}

test_that("the default is 14 days, and Inf keeps no record of silent slices", {
  d <- dormant_panel()
  a <- lineage_fit(d$data, d$date)
  b <- lineage_fit(d$data, d$date, dormant_half_life = 14)
  expect_identical(a$obs, b$obs)
  expect_identical(a$state$sampler, b$state$sampler)
  expect_identical(a$params$dormant_half_life, 14)
  off <- lineage_fit(d$data, d$date, dormant_half_life = Inf)
  expect_null(off$state$sampler$silent)
  expect_identical(off$params$dormant_half_life, Inf)
})

test_that("a fit saved without dormant_half_life updates with the full carry", {
  d <- dormant_panel()
  early <- d$data[d$data$obs %in% names(d$date)[d$info$week <= 8], ]
  late <- d$data[!d$data$obs %in% early$obs, ]
  old <- lineage_fit(early, d$date, dormant_half_life = Inf)
  # As saved by lineagedp 0.4.1: no dormant_half_life among the settings.
  old$state$model_args$dormant_half_life <- NULL
  old$params$dormant_half_life <- NULL
  full <- lineage_fit(rbind(early, late), d$date, dormant_half_life = Inf)
  up <- lineage_update(old, late, d$date)
  expect_identical(up$obs$lineage, full$obs$lineage)
})

test_that("slices before any lineage goes silent are fitted as without it", {
  d <- dormant_panel()
  a <- lineage_fit(d$data, d$date)
  b <- lineage_fit(d$data, d$date, dormant_half_life = 7)
  before <- a$obs$slice < min(d$silent)
  # Every lineage has observations in every slice up to then, so nothing
  # fades.
  expect_identical(a$obs$lineage[before], b$obs$lineage[before])
  expect_identical(
    a$slices$log_joint[seq_len(min(d$silent) - 1)],
    b$slices$log_joint[seq_len(min(d$silent) - 1)]
  )
})

test_that("a lineage that changed while silent keeps its identity", {
  d <- dormant_panel()
  fit <- lineage_fit(d$data, d$date, dormant_half_life = 7)
  o <- fit$obs[match(d$info$obs, fit$obs$obs), ]
  main <- function(w) {
    x <- o$lineage[d$info$truth == 1 & d$info$week %in% w]
    as.integer(names(which.max(table(x))))
  }
  back <- max(d$silent) + 1
  expect_identical(main(back:(back + 2)), main(min(d$silent) - 1))
})

test_that("dormant_half_life must be one positive number", {
  d <- dormant_panel(weeks = 3, gap = 1)
  for (bad in list(0, -7, NA_real_, c(7, 14), "7")) {
    expect_error(
      lineage_fit(d$data, d$date, dormant_half_life = bad),
      "dormant_half_life"
    )
  }
})
