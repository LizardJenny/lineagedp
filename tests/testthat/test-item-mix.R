# item_mix() is tapply(weighted copies, list(group, key), sum) over row sums,
# worked out without a call per cell and with only the distinct groups and keys
# turned into text. Every number and every row and column name must be the one
# tapply gives, whatever the columns are made of.
mix_by_tapply <- function(data, group) {
  key <- as.character(data$item)
  if ("part" %in% names(data)) {
    key <- paste(data$part, data$item, sep = ": ")
  }
  m <- tapply(
    as.numeric(data$count),
    list(group = as.character(group), item = key),
    sum,
    default = 0
  )
  m <- array(m, dim = dim(m), dimnames = dimnames(m))
  m / rowSums(m)
}

test_that("item_mix() is the tapply table for every kind of column", {
  sim <- simulate_lineages(weeks = 5, obs_per_week = 30, seed = 3)
  data <- sim$data
  truth <- sim$info$lineage[match(data$obs, sim$info$obs)]
  rows <- seq_len(nrow(data))
  no_part <- data[setdiff(names(data), "part")]

  expect_identical(item_mix(data, truth), mix_by_tapply(data, truth))
  expect_identical(item_mix(data, data$obs), mix_by_tapply(data, data$obs))
  expect_identical(item_mix(no_part, truth), mix_by_tapply(no_part, truth))
  expect_identical(
    item_mix(data),
    mix_by_tapply(data, rep("all", nrow(data)))
  )

  as_factors <- transform(data, item = factor(item), part = factor(part))
  expect_identical(
    item_mix(as_factors, factor(truth)),
    mix_by_tapply(data, truth)
  )

  # Rows with no group are left out; a missing item is the item "NA".
  some_missing <- ifelse(rows %% 7 == 0, NA, truth)
  expect_identical(
    item_mix(data, some_missing),
    mix_by_tapply(data, some_missing)
  )
  missing_items <- transform(data, item = ifelse(rows %% 11 == 0, NA, item))
  expect_identical(
    item_mix(missing_items, truth),
    mix_by_tapply(missing_items, truth)
  )

  # Groups that are numbers are named as as.character() writes them.
  thirds <- as.numeric(data$obs) / 3
  expect_identical(item_mix(data, thirds), mix_by_tapply(data, thirds))
})

test_that("item_mix() pools a part and an item that paste to the same key", {
  data <- data.frame(
    obs = 1:4,
    item = c("b: c", "c", "x", "x"),
    part = c("a", "a: b", "a", "a"),
    count = 1:4
  )
  group <- c(1, 1, 2, 2)
  mix <- item_mix(data, group)
  expect_identical(mix, mix_by_tapply(data, group))
  expect_identical(colnames(mix), c("a: b: c", "a: x"))
})
