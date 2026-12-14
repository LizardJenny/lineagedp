# Progress reporting (`verbose`) in lineage_fit(), lineage_tune() and
# lineage_variants(): what it prints, and that it never changes a result.

sim <- simulate_lineages(
  weeks = 6,
  obs_per_week = 30,
  births = 4,
  offshoots = NULL,
  seed = 4
)

fit_sim <- function(...) {
  lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    ...
  )
}
drop_seconds <- function(r) r[, setdiff(names(r), "seconds")]
strip_time <- function(x) {
  x$seconds <- NULL
  x
}

test_that("a verbose fit prints one line per slice and is the same fit as a quiet one", {
  quiet <- fit_sim(
    seed = 3,
    holdout = rep(c(TRUE, FALSE, FALSE, FALSE), length.out = nrow(sim$info))
  )
  out <- capture.output(
    loud <- fit_sim(
      seed = 3,
      holdout = rep(c(TRUE, FALSE, FALSE, FALSE), length.out = nrow(sim$info)),
      verbose = TRUE
    )
  )
  expect_length(out, 6)
  expect_match(
    out,
    "^slice [1-6]/6: [0-9]+ observations, [0-9]+ lineages used, [0-9]+ open, [0-9.]+s elapsed$"
  )
  expect_identical(strip_time(loud), strip_time(quiet))
  expect_silent(fit_sim(seed = 3))
})

test_that("verbose leaves other sampler paths unchanged too", {
  for (args in list(
    list(carry_items = "asked"),
    list(flux_detect = 0.2),
    list(split_merge = 0)
  )) {
    quiet <- do.call(fit_sim, c(args, seed = 5))
    capture.output(loud <- do.call(fit_sim, c(args, seed = 5, verbose = TRUE)))
    expect_identical(strip_time(loud), strip_time(quiet))
  }
})

test_that("lineage_tune(verbose = TRUE) reports every fit and does not change the results", {
  tune_sim <- function(...) {
    lineage_tune(
      sim$data,
      sim$info$date,
      sim$info$label,
      item_weights = sim$item_weights,
      part_weights = sim$part_weights,
      n = 3,
      ...
    )
  }
  quiet <- tune_sim()
  msgs <- character()
  loud <- withCallingHandlers(tune_sim(verbose = TRUE), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  msgs <- trimws(msgs)
  n_fits <- 4 * 2
  expect_length(msgs, n_fits + 1)
  expect_equal(msgs[1], "4 configurations x 2 seeds: 8 fits")
  expect_match(
    msgs[2:n_fits],
    "^[0-9]+/8 fits done, [0-9]+s elapsed, about [0-9]+s left \\(config [0-3], seed [12]\\)$"
  )
  expect_match(
    msgs[n_fits + 1],
    "^8/8 fits done, [0-9]+s elapsed \\(config 3, seed 2\\)$"
  )
  expect_identical(drop_seconds(loud$results), drop_seconds(quiet$results))
  expect_identical(loud$by_seed$heldout, quiet$by_seed$heldout)

  if (.Platform$OS.type == "unix") {
    msgs <- character()
    forked <- withCallingHandlers(
      tune_sim(cores = 2, backend = "multicore", verbose = TRUE),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_length(msgs, n_fits + 1)
    expect_setequal(
      sub(".*\\((config [0-9], seed [0-9])\\)\n$", "\\1", msgs[-1]),
      paste0("config ", rep(0:3, each = 2), ", seed ", 1:2)
    )
    expect_identical(drop_seconds(forked$results), drop_seconds(quiet$results))
  }

  skip_on_cran()
  skip_if_not_installed("future.apply")
  old <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old))
  msgs <- character()
  fut <- withCallingHandlers(tune_sim(verbose = TRUE), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_length(msgs, n_fits + 1)
  expect_identical(drop_seconds(fut$results), drop_seconds(quiet$results))
})

test_that("verbose tuning with a socket cluster gives the same results", {
  skip_on_cran()
  # The workers load the installed package, so this runs only where it is
  # installed.
  skip_if_not("lineagedp" %in% rownames(utils::installed.packages()))
  tune_sim <- function(...) {
    lineage_tune(sim$data, sim$info$date, n = 2, seeds = 1:2, ...)
  }
  quiet <- tune_sim()
  msgs <- capture.output(
    loud <- tune_sim(cores = 2, backend = "cluster", verbose = TRUE),
    type = "message"
  )
  expect_length(msgs, 3 * 2 + 1)
  expect_identical(drop_seconds(loud$results), drop_seconds(quiet$results))
})

test_that("verbose is not a setting to tune", {
  expect_error(
    lineage_tune(
      sim$data,
      sim$info$date,
      space = list(verbose = c(TRUE, FALSE))
    ),
    "can't tune verbose"
  )
})

test_that("lineage_variants(verbose = TRUE) reports each lineage and gives the same variants", {
  f <- fit_sim(seed = 1)
  for (cores in c(1, if (.Platform$OS.type == "unix") 2)) {
    quiet <- lineage_variants(f, sim$data, min_n = 20, cores = cores)
    msgs <- capture.output(
      loud <- lineage_variants(
        f,
        sim$data,
        min_n = 20,
        cores = cores,
        verbose = TRUE
      ),
      type = "message"
    )
    n_split <- length(quiet$params$split)
    expect_length(msgs, n_split + 1)
    expect_equal(
      msgs[1],
      paste(n_split, "lineages with 20 or more observations to split")
    )
    expect_match(
      msgs[-1],
      "^[0-9]+/[0-9]+ lineages done, .*\\(lineage [0-9]+: [0-9]+ observations, [0-9]+ variants\\)$"
    )
    expect_identical(loud, quiet)
  }
  quiet <- lineage_variants(f, sim$data, method = "pooled", min_n = 20)
  msgs <- capture.output(
    loud <- lineage_variants(
      f,
      sim$data,
      method = "pooled",
      min_n = 20,
      verbose = TRUE
    ),
    type = "message"
  )
  expect_length(msgs, 1)
  expect_match(msgs, "split together in")
  expect_identical(loud, quiet)
})

test_that("the forked pool keeps the order, reports each job and survives a dead process", {
  skip_on_os("windows")
  seen <- integer()
  # mccollect() warns about the dead process, as mclapply() does.
  out <- suppressWarnings(lineagedp:::mc_pool(
    1:6,
    function(i) {
      if (i == 4) {
        tools::pskill(Sys.getpid())
      }
      Sys.sleep(0.05 * (6 - i))
      i^2
    },
    cores = 3,
    on_done = function(i, r) seen <<- c(seen, i)
  ))
  expect_setequal(seen, 1:6)
  expect_null(out[[4]])
  expect_equal(unlist(out[-4]), c(1, 4, 9, 25, 36))
})

test_that("durations read as seconds, minutes or hours", {
  f <- lineagedp:::format_seconds
  expect_equal(f(4.4), "4s")
  expect_equal(f(125), "2m 05s")
  expect_equal(f(3 * 3600 + 7 * 60 + 30), "3h 07m")
})
