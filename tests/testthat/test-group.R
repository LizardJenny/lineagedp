# The name-grouping switch (`group_start`, groupStart in the JavaScript): the
# package must give the JavaScript's lineages with grouped placement on and off.
skip_if_not_installed("jsonlite")

fit_group <- function(g, ...) {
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

same_group_as_js <- function(fit, g) {
  z <- g$z
  z[z < 0] <- NA
  first <- unique(z[order(g$slice)])
  first <- first[!is.na(first)]
  expect_identical(fit$obs$lineage, match(z, first))
  expect_identical(fit$obs$slice, as.integer(g$slice + 1L))
}

test_that("grouped placement (the default) matches the JavaScript", {
  g <- read_golden("group-on")
  fit <- fit_group(g)
  same_group_as_js(fit, g)
  expect_identical(fit, fit_group(g, group_start = TRUE))
})

test_that("one-at-a-time placement matches the JavaScript and differs from grouped placement here", {
  g <- read_golden("group-off")
  fit <- fit_group(g, group_start = FALSE)
  same_group_as_js(fit, g)
  expect_false(fit$params$group_start)
  # In this data a new deck that shares 7 of its 10 cards with an older one gets
  # its own lineage only when its first week's lists are placed as a group.
  on <- fit_group(read_golden("group-on"))
  expect_gt(length(unique(on$obs$lineage)), length(unique(fit$obs$lineage)))
})

test_that("one-at-a-time placement with other settings matches", {
  g <- read_golden("group-off-settings")
  same_group_as_js(
    fit_group(
      g,
      group_start = FALSE,
      min_label = 3,
      seed = 3,
      label_weight = 0.5
    ),
    g
  )
})

test_that("group_start is checked", {
  g <- read_golden("group-on")
  expect_error(fit_group(g, group_start = NA), "group_start")
  expect_error(fit_group(g, group_start = "no"), "group_start")
})
