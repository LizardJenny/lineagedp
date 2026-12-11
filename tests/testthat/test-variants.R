# lineage_variants() and promote_variants() against the JavaScript (rcrpBuilds for the temporal method,
# splitBuilds and promoteBuilds for the pooled one), on the golden files made by tools/make-golden.mjs.
skip_if_not_installed("jsonlite")

read_variants_golden <- function(id) {
  g <- jsonlite::fromJSON(testthat::test_path("golden", paste0(id, ".json")), simplifyVector = FALSE)
  rows <- g$rows
  number <- function(k) vapply(rows, function(r) as.numeric(r[[k]]), 0)
  item <- vapply(rows, function(r) r[[2]], "")

  g$data <- data.frame(
    obs = as.integer(number(1)),
    item = item,
    count = number(3),
    part = ifelse(number(4) == 1, "secondary", "primary"),
    stringsAsFactors = FALSE
  )
  low <- unique(item[number(5) == 1])
  g$item_weights <- stats::setNames(rep(0.3, length(low)), low)
  g$part_weights <- c(secondary = 0.55)

  z <- unlist(g$z)
  z[z < 0] <- NA
  g$fit <- data.frame(obs = as.character(seq_along(z) - 1L), lineage = as.integer(z))
  if (!is.null(g$date)) g$fit$date <- as.Date(unlist(g$date))
  g
}

# The JavaScript's option names, translated to the package's arguments.
variants_args <- function(opts) {
  split <- opts$split
  args <- list(
    method = "pooled",
    min_n = opts$min %||% 40,
    alpha = split$splitAlpha %||% 0.5,
    carry = split$splitTight %||% 50,
    init = split$splitInit %||% 4,
    sweeps = split$splitSweeps %||% 30,
    min_size = split$minClusterSize %||% 5,
    evidence = split$evidence %||% 0.25,
    seed = opts$seed %||% 1
  )
  args
}
temporal_args <- function(opts) {
  r <- opts$rcrp
  list(
    method = "temporal",
    min_n = opts$min %||% 40,
    alpha = r$alpha %||% 0.5,
    carry = r$tight %||% 500,
    evidence = r$evidence %||% 0.35,
    base = r$baseStrength %||% 50,
    split_merge = r$splitMerge %||% 5,
    split_near = r$smNear %||% 0.9,
    split_scans = r$smScans %||% 2,
    stop_after = r$stopAfter %||% 3,
    slice_days = r$sliceDays %||% 7,
    half_life = r$halfLifeDays %||% 7,
    beta = r$beta %||% 0.03,
    min_mass = r$minMass %||% 0.05,
    sweeps = r$sweeps %||% 30,
    min_size = r$minSize %||% 5,
    seed = opts$seed %||% 1
  )
}
promote_args <- function(opts) {
  list(min_n = opts$nmin %||% 100, signature = opts$sig %||% 5, hi = opts$hi %||% 0.75,
       lo = opts$lo %||% 0.15)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# Same lineages split, in the same order, into the same variants, numbered the same way (biggest first).
expect_same_variants <- function(b, g) {
  expect_identical(b$params$split, as.integer(unlist(g$lineages)))
  for (li in seq_along(g$builds)) {
    k <- b$params$split[li]
    js <- g$builds[[li]]
    in_k <- b$obs$lineage %in% k
    expect_equal(max(b$obs$variant[in_k]), length(js))
    for (j in seq_along(js)) {
      ours <- sort(as.integer(b$obs$obs[in_k & b$obs$variant == j]))
      expect_identical(ours, sort(as.integer(unlist(js[[j]]))))
    }
  }
}

check_temporal <- function(id) {
  g <- read_variants_golden(id)
  b <- do.call(lineage_variants, c(list(g$fit, g$data, g$item_weights, g$part_weights),
                                   temporal_args(g$opts)))
  expect_same_variants(b, g)
  invisible(b)
}

check_variants <- function(id) {
  g <- read_variants_golden(id)
  b <- do.call(lineage_variants, c(list(g$fit, g$data, g$item_weights, g$part_weights),
                                 variants_args(g$opts)))
  expect_same_variants(b, g)

  # Same promotions, with the same signature items.
  p <- do.call(promote_variants, c(list(b, g$data, g$item_weights, g$part_weights), promote_args(g$opts)))
  js_z <- unlist(g$promoted)
  js_z[js_z < 0] <- NA
  expect_identical(p$obs$lineage, as.integer(js_z))

  expect_equal(nrow(p$offshoots), length(g$offshoots))
  for (o in seq_along(g$offshoots)) {
    js <- g$offshoots[[o]]
    expect_equal(p$offshoots$lineage[o], js$id)
    expect_equal(p$offshoots$parent[o], js$parent)
    expect_equal(p$offshoots$n[o], js$n)
    for (side in c("signature", "parent_signature")) {
      js_side <- if (side == "signature") js$own else js$parentOwn
      ours <- p$offshoots[[side]][[o]]
      expect_identical(ours$item, vapply(js_side, function(x) x[[1]], ""))
      expect_equal(round(ours$share, 2), vapply(js_side, function(x) x[[2]], 0))
      expect_equal(round(ours$share_other, 2), vapply(js_side, function(x) x[[3]], 0))
    }
  }
  invisible(list(variants = b, promoted = p))
}

test_that("temporal variants of a temporal fit match the JavaScript", {
  check_temporal("variants-temporal-names")
})

test_that("a drifting lineage stays one temporal variant, as in the JavaScript", {
  b <- check_temporal("variants-temporal-drift")
  expect_equal(max(b$obs$variant), 1)
})

test_that("two variants side by side are found, as in the JavaScript", {
  b <- check_temporal("variants-temporal-two")
  expect_equal(max(b$obs$variant[b$obs$lineage == 1]), 2)
})

test_that("other temporal settings match, with and without the base measure and split-merge", {
  check_temporal("variants-temporal-settings")
  check_temporal("variants-temporal-plain")
})

test_that("temporal variants take dates from a lineage_fit or from `date`", {
  sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 2)
  fit <- lineage_fit(sim$data, sim$info$date, sim$info$label, item_weights = sim$item_weights,
                     part_weights = sim$part_weights)
  a <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights, min_n = 20)
  lin <- fit$obs[, c("obs", "lineage")]
  b <- lineage_variants(lin, sim$data, sim$item_weights, sim$part_weights, min_n = 20,
                        date = stats::setNames(fit$obs$date, fit$obs$obs))
  expect_identical(a$obs, b$obs)
  expect_identical(a$params$method, "temporal")
  expect_error(lineage_variants(lin, sim$data), "date")
})

test_that("temporal variants are the same fitted on two cores", {
  skip_on_os("windows")
  sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 2)
  fit <- lineage_fit(sim$data, sim$info$date, sim$info$label, item_weights = sim$item_weights,
                     part_weights = sim$part_weights)
  a <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights, min_n = 20)
  b <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights, min_n = 20, cores = 2)
  expect_identical(a$obs, b$obs)
  expect_identical(a$variants, b$variants)
  expect_error(lineage_variants(fit, sim$data, cores = 0), "cores")
})

test_that("pooled variants of a temporal fit match the JavaScript", {
  check_variants("variants-names")
})

test_that("a lineage with two distinct variants is split and promoted, as in the JavaScript", {
  r <- check_variants("variants-shells")
  expect_equal(nrow(r$promoted$offshoots), 1)
})

test_that("other settings match", {
  check_variants("variants-settings")
})

test_that("variants that differ only in copy counts are not promoted", {
  one <- function(o, own, qty) {
    data.frame(obs = o, item = c(sprintf("shell %d", 1:9), own), count = c(rep(4, 9), rep(qty, 6)))
  }
  a <- sprintf("a %d", 1:6)
  data <- do.call(rbind, c(lapply(1:150, function(o) one(o, a, 4)), lapply(151:270, function(o) one(o, a, 1))))
  lin <- data.frame(obs = as.character(1:270), lineage = 1L)
  b <- lineage_variants(lin, data, method = "pooled")
  p <- promote_variants(b, data)
  expect_identical(promote_variants(lin, data), p)
  expect_equal(nrow(p$offshoots), 0)
  expect_true(all(p$obs$lineage == 1))
})

test_that("bad input is refused", {
  expect_error(lineage_variants(list(), data.frame(obs = 1, item = "x", count = 1)), "lineage")
  expect_error(promote_variants(list(), data.frame()), "lineage")
  expect_error(lineage_variants(data.frame(obs = "1", lineage = 1L), data.frame(obs = 1, item = "x", count = 1),
                                method = "other"), "should be one of")
})

test_that("flex weights favour items that vary within a lineage and keep the lineage's total", {
  # 4 observations: a core item in all, a flex item in half, a rare item in one.
  data <- data.frame(obs = rep(1:4, each = 3),
                     item = rep(c("core", "flex", "rare"), 4),
                     count = c(4, 2, 1, 4, 2, 0, 4, 0, 0, 4, 0, 0))
  token <- paste("", data$item, sep = "\r")
  x <- data$count
  w <- lineagedp:::flex_weights(x, token, data$obs, data$count, list(1:4), flex = 1)
  expect_equal(sum(w), sum(x))
  expect_true(all(w[data$item == "core"] == 0))
  per <- w / ifelse(x > 0, x, NA)
  expect_gt(per[data$item == "flex"][1], per[data$item == "rare"][1])
  expect_identical(lineagedp:::flex_weights(x, token, data$obs, data$count, list(1:4), flex = 0) * 1, x * 1)
})

test_that("flex = 0 is the default pass, and flex is checked", {
  sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 2)
  fit <- lineage_fit(sim$data, sim$info$date, sim$info$label, item_weights = sim$item_weights,
                     part_weights = sim$part_weights)
  a <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights, min_n = 20)
  b <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights, min_n = 20, flex = 0)
  expect_identical(a$obs, b$obs)
  f <- lineage_variants(fit, sim$data, sim$item_weights, sim$part_weights, min_n = 20, flex = 1)
  expect_identical(f$params$flex, 1)
  expect_equal(nrow(f$obs), nrow(a$obs))
  expect_error(lineage_variants(fit, sim$data, flex = 2), "flex")
})
