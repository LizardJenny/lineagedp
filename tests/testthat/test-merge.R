# Forward-only merges: the package must give the JavaScript's lineages, before
# and after the merges, and its merges.
skip_if_not_installed("jsonlite")

fit_merge <- function(g, ...) {
  lineage_fit(
    g$data,
    g$date,
    label = g$name,
    item_weights = g$item_weights,
    part_weights = g$part_weights,
    merge = TRUE,
    smoothing = "all",
    rng = "mulberry32",
    ...
  )
}

renumber <- function(z, slice) {
  z[z < 0] <- NA
  first <- unique(z[order(slice)])
  first <- first[!is.na(first)]
  list(first = first, z = match(z, first))
}

same_merges_as_js <- function(fit, g) {
  raw <- renumber(g$z, g$slice)
  expect_identical(fit$obs$lineage_raw, raw$z)
  merged <- unlist(g$zMerged)
  merged[merged < 0] <- NA
  expect_identical(fit$obs$lineage, match(merged, raw$first))
  ms <- g$merges
  expect_identical(nrow(fit$merges), length(ms))
  if (length(ms)) {
    expect_identical(
      fit$merges$slice,
      vapply(ms, function(m) as.integer(m$slice) + 1L, 1L)
    )
    expect_identical(
      fit$merges$merged,
      match(vapply(ms, function(m) as.integer(m$merged), 1L), raw$first)
    )
    expect_identical(
      fit$merges$into,
      match(vapply(ms, function(m) as.integer(m$into), 1L), raw$first)
    )
    expect_equal(
      fit$merges$log_bf,
      vapply(ms, function(m) as.numeric(m$logBF), 0)
    )
  }
}

test_that("with the name guard off, the two parallel clusters merge as in the JavaScript", {
  g <- read_golden("merge-off")
  fit <- fit_merge(g, merge_names = NULL)
  same_merges_as_js(fit, g)
  expect_gt(nrow(fit$merges), 0)
  # Forward only: before the first merge, every observation keeps its own-slice
  # lineage.
  first <- min(fit$merges$slice)
  before <- fit$obs$slice < first
  expect_identical(
    fit$obs$lineage[before & fit$obs$lineage_raw != fit$merges$merged[1]],
    fit$obs$lineage_raw[before & fit$obs$lineage_raw != fit$merges$merged[1]]
  )
})

test_that("the default name guard keeps two large, differently named clusters apart", {
  g <- read_golden("merge-guard")
  fit <- fit_merge(g)
  same_merges_as_js(fit, g)
  expect_identical(nrow(fit$merges), 0L)
})

test_that("a label-overlap guard and other settings match", {
  g <- read_golden("merge-overlap")
  same_merges_as_js(fit_merge(g, merge_names = 0.5, merge_names_min = 5), g)
  g <- read_golden("merge-settings")
  fit <- fit_merge(
    g,
    merge_names = NULL,
    merge_cos = 0.5,
    merge_evidence = 0.35,
    merge_window = 4,
    merge_min_weeks = 3,
    merge_min_obs = 4,
    merge_margin = 1,
    seed = 3
  )
  same_merges_as_js(fit, g)
  expect_gt(nrow(fit$merges), 0)
})

test_that("merges are off by default and leave the fit unchanged", {
  g <- read_golden("merge-off")
  plain <- lineage_fit(
    g$data,
    g$date,
    label = g$name,
    item_weights = g$item_weights,
    part_weights = g$part_weights,
    smoothing = "all"
  )
  expect_null(plain$merges)
  expect_null(plain$obs$lineage_raw)
  # Up to the first merge the fit with merges is the plain fit.
  first <- min(vapply(g$merges, function(m) as.integer(m$slice), 1L)) + 1L
  before <- plain$obs$slice < first
  expect_identical(plain$obs$lineage[before], renumber(g$z, g$slice)$z[before])
})

test_that("merge settings are checked", {
  g <- read_golden("merge-off")
  expect_error(fit_merge(g, merge_names = "sometimes"), "merge_names")
  expect_error(fit_merge(g, merge_window = 0), "merge_window")
  expect_error(lineage_fit(g$data, g$date, merge = NA), "merge")
})
