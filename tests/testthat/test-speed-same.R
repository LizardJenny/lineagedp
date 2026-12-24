# The sampler's speed-ups (cached lgam values, the nearest-neighbour scan for
# split-merge pairs, sparse clusters made dense once they are big) must not
# change a single draw. These lineages were recorded with the sampler before
# those changes (lineagedp at PR 22).
test_that("split-merge fits are bit for bit those of the sampler before the speed-ups", {
  skip_if_not_installed("jsonlite")
  want <- jsonlite::read_json(
    test_path("recorded", "split-merge-lineages.json"),
    simplifyVector = TRUE
  )
  sim <- simulate_lineages(weeks = 6, obs_per_week = 80, seed = 11)
  lab <- setNames(
    ifelse(
      seq_len(nrow(sim$info)) %% 3 == 0,
      NA,
      as.character(sim$info$lineage)
    ),
    sim$info$obs
  )
  static <- lineage_fit(
    sim$data,
    sim$info$date,
    slice_days = 400,
    split_merge = 20,
    split_near = 0.9,
    sweeps = 6,
    seed = 5,
    rng = "mulberry32",
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    smoothing = "all"
  )
  temporal <- lineage_fit(
    sim$data,
    sim$info$date,
    label = lab,
    split_merge = 10,
    sweeps = 6,
    seed = 6,
    rng = "mulberry32",
    merge = TRUE,
    smoothing = "all"
  )
  expect_identical(static$obs$lineage, as.integer(want$static))
  expect_identical(temporal$obs$lineage, as.integer(want$temporal))
})

test_that("the nearest-neighbour table on several threads gives the same fit", {
  sim <- simulate_lineages(weeks = 6, obs_per_week = 80, seed = 11)
  one <- lineage_fit(
    sim$data,
    sim$info$date,
    slice_days = 400,
    split_merge = 20,
    sweeps = 4,
    seed = 5
  )
  old <- options(lineagedp.threads = 3)
  on.exit(options(old))
  three <- lineage_fit(
    sim$data,
    sim$info$date,
    slice_days = 400,
    split_merge = 20,
    sweeps = 4,
    seed = 5
  )
  expect_identical(three$obs$lineage, one$obs$lineage)
})
