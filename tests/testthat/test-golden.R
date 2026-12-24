skip_if_not_installed("jsonlite")

fit_golden <- function(g, label = g$name, ...) {
  # smoothing = "all" is the JavaScript's model (the whole data's items and
  # labels in every slice); it keeps the full carry for silent lineages,
  # and mulberry32 is its random number generator.
  lineage_fit(
    g$data,
    g$date,
    label = label,
    item_weights = g$item_weights,
    part_weights = g$part_weights,
    smoothing = "all",
    dormant_half_life = Inf,
    rng = "mulberry32",
    ...
  )
}

same_as_js <- function(fit, g) {
  # The package numbers lineages in order of first appearance; renumber the
  # JavaScript's the same way.
  z <- g$z
  z[z < 0] <- NA
  first <- unique(z[order(g$slice)])
  first <- first[!is.na(first)]

  expect_identical(fit$obs$lineage, match(z, first))
  expect_identical(fit$obs$slice, as.integer(g$slice + 1L))
}

test_that("default fit with labels matches the JavaScript fit", {
  g <- read_golden("names")
  same_as_js(fit_golden(g), g)
})

test_that("fit without labels matches", {
  g <- read_golden("no-names")
  fit <- fit_golden(g, label = NULL)
  same_as_js(fit, g)
})

test_that("flux carry matches, and the flux slices are the same", {
  g <- read_golden("flux")
  fit <- fit_golden(g, flux_dates = "2031-12-15", flux_carry = 300)
  same_as_js(fit, g)
  expect_identical(which(fit$slices$flux), as.integer(unlist(g$flux)) + 1L)
})

test_that("held-out observations and their log predictive match", {
  g <- read_golden("holdout")
  hold <- unlist(g$holdout)
  fit <- fit_golden(g, seed = 7, holdout = hold)
  same_as_js(fit, g)
  expect_equal(fit$heldout$ahead, num(g$heldout$ahead)[hold], tolerance = 1e-9)
  expect_equal(
    fit$heldout$within,
    num(g$heldout$within)[hold],
    tolerance = 1e-9
  )
})

test_that("other settings match", {
  g <- read_golden("settings")
  fit <- fit_golden(
    g,
    seed = 3,
    carry = 200,
    half_life = 10,
    alpha = 1.5,
    beta = 0.05,
    sweeps = 12,
    label_weight = 0.5,
    min_label = 3
  )
  same_as_js(fit, g)
})
