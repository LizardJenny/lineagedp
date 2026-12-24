# Guarded split-merge: the package must give the JavaScript's lineages and
# split-merge counts for the same seed. Data (tools/make-golden-split.mjs): Deck
# A has two builds, 2 main-deck cards of their own each.
skip_if_not_installed("jsonlite")

fit_split <- function(g, ...) {
  lineage_fit(
    g$data,
    g$date,
    label = g$name,
    item_weights = g$item_weights,
    part_weights = g$part_weights,
    smoothing = "all",
    rng = "mulberry32",
    ...
  )
}

renumber <- function(z, slice) {
  z[z < 0] <- NA
  first <- unique(z[order(slice)])
  first <- first[!is.na(first)]
  match(z, first)
}

same_as_js <- function(fit, g) {
  expect_identical(fit$obs$lineage, renumber(g$z, g$slice))
  sm <- g$splitMerge
  if (is.null(sm)) {
    expect_null(fit$split_merge)
  } else {
    expect_identical(
      fit$split_merge$tried,
      vapply(
        sm[c("split", "merge", "realloc")],
        function(v) as.integer(v[[1]]),
        1L,
        USE.NAMES = FALSE
      )
    )
    expect_identical(
      fit$split_merge$taken,
      vapply(
        sm[c("split", "merge", "realloc")],
        function(v) as.integer(v[[2]]),
        1L,
        USE.NAMES = FALSE
      )
    )
    expect_identical(fit$split_merge$guarded[1], as.integer(sm$guarded))
  }
}

deck_a_lineages <- function(fit, g) {
  length(unique(fit$obs$lineage[unlist(g$truth) == 0]))
}

test_that("split-merge is off by default and the fit is the plain Gibbs fit", {
  g <- read_golden("split-gibbs")
  fit <- fit_split(g)
  same_as_js(fit, g)
  expect_identical(deck_a_lineages(fit, g), 1L)
})

test_that("unguarded split-merge cuts a deck's two builds into two lineages, as in the JavaScript", {
  g <- read_golden("split-plain")
  fit <- fit_split(g, split_merge = 20, split_guard = NULL)
  same_as_js(fit, g)
  expect_identical(deck_a_lineages(fit, g), 2L)
})

test_that("the split guard keeps the two builds one lineage, as in the JavaScript", {
  g <- read_golden("split-guard")
  fit <- fit_split(g, split_merge = 20)
  same_as_js(fit, g)
  expect_identical(deck_a_lineages(fit, g), 1L)
  expect_gt(fit$split_merge$guarded[1], 0L)
  expect_identical(
    fit$params$split_settings$guard,
    c(sig = 5, hi = 0.75, lo = 0.15)
  )
  # The guard's defaults leave out the low-weight items and part; naming them
  # gives the same fit.
  low <- names(g$item_weights)
  same_as_js(
    fit_split(
      g,
      split_merge = 20,
      split_guard_parts = "primary",
      split_guard_drop = low
    ),
    g
  )
})

test_that("guard settings and split scans match the JavaScript", {
  g <- read_golden("split-guard-settings")
  fit <- fit_split(
    g,
    split_merge = 20,
    split_guard = c(sig = 2, hi = 0.6, lo = 0.2),
    split_scans = 3
  )
  same_as_js(fit, g)
  # two own cards each pass a guard of 2
  expect_identical(deck_a_lineages(fit, g), 2L)
})

test_that("split-merge settings are checked", {
  g <- read_golden("split-gibbs")
  expect_error(fit_split(g, split_merge = -1), "split_merge")
  expect_error(fit_split(g, split_merge = 2.5), "split_merge")
  expect_error(fit_split(g, split_near = 2), "split_near")
  expect_error(fit_split(g, split_guard = c(sig = 0)), "split_guard")
  expect_error(fit_split(g, split_guard = c(foo = 1)), "split_guard")
  expect_error(fit_split(g, split_guard = c(hi = 1.5)), "split_guard")
})
