# The samplers' random number generators: R's by default, mulberry32 to repeat
# earlier fits. Fits that must match the JavaScript with mulberry32 are in the
# golden tests.

sim <- simulate_lineages(weeks = 6, obs_per_week = 30, seed = 8)
date <- setNames(sim$info$date, sim$info$obs)

fit_sim <- function(...) lineage_fit(sim$data, date, sweeps = 5, ...)

# Every function that runs a sampler, on small data, with the arguments given.
samplers <- list(
  fit = fit_sim,
  rcrp = function(...) {
    lineage_baseline(sim$data, date, method = "rcrp", sweeps = 5, ...)
  },
  weekly = function(...) {
    lineage_baseline(sim$data, date, method = "weekly", sweeps = 5, ...)
  },
  variants = function(...) {
    lineage_variants(one_lineage, sim$data, date = date, sweeps = 5, ...)
  },
  pooled = function(...) {
    lineage_variants(one_lineage, sim$data, method = "pooled", ...)
  },
  promoted = function(...) promote_variants(one_lineage, sim$data, ...),
  tree = function(...) {
    lineage_tree(one_lineage, sim$data, date = date, sweeps = 5, ...)
  },
  bhc = function(...) lineage_bhc(sim$data, exact_max = 20, ...),
  ncrp = function(...) {
    lineage_ncrp(sim$data, date, sweeps = 5, split_merge = 5, ...)
  }
)
one_lineage <- data.frame(obs = sim$info$obs, lineage = 1L)

# Runs `code` in a session with the given generator state, then puts the test
# session's own state back.
with_session_rng <- function(set, code) {
  kinds <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(kinds))
    set.seed(NULL)
  })
  set()
  code
}

test_that("a seed gives the same result whatever generator the session uses", {
  for (id in names(samplers)) {
    run <- samplers[[id]]
    here <- run(seed = 4)
    there <- with_session_rng(
      function() set.seed(99, "L'Ecuyer-CMRG", "Box-Muller"),
      run(seed = 4)
    )
    expect_identical(there, here, info = id)
  }
})

test_that("the session's random number stream is left as it was", {
  for (rng in sampler_rngs) {
    for (id in names(samplers)) {
      with_session_rng(function() set.seed(3, "L'Ecuyer-CMRG"), {
        before <- .Random.seed
        samplers[[id]](rng = rng)
        expect_identical(.Random.seed, before, info = paste(id, rng))
        expect_identical(RNGkind()[1], "L'Ecuyer-CMRG", info = paste(id, rng))
      })
    }
  }
})

test_that("a session that has drawn nothing yet has no stream after a fit", {
  for (rng in sampler_rngs) {
    with_session_rng(
      function() {
        RNGkind("Wichmann-Hill")
        rm(".Random.seed", envir = globalenv())
      },
      {
        fit_sim(rng = rng)
        expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
        expect_identical(RNGkind()[1], "Wichmann-Hill")
      }
    )
  }
})

test_that("the session's stream is put back after an error in the sampler", {
  with_session_rng(function() set.seed(3), {
    before <- .Random.seed
    expect_error(
      with_sampler_rng("mersenne-twister", 1, stop("in the sampler")),
      "in the sampler"
    )
    expect_identical(.Random.seed, before)
  })
})

test_that("the default draws are those of R's Mersenne Twister", {
  draws <- with_sampler_rng("mersenne-twister", 42, stats::runif(3))
  expected <- with_session_rng(
    function() set.seed(42, "Mersenne-Twister", "Inversion", "Rejection"),
    stats::runif(3)
  )
  expect_identical(draws, expected)
  expect_identical(fit_sim()$params$rng, "mersenne-twister")

  # A fit's state moves on from its seed's, and holds R's whole state.
  start <- with_sampler_rng("mersenne-twister", 1, sampler_rng_state())
  end <- fit_sim(seed = 1)$state$sampler$rng
  expect_length(end, 626)
  expect_false(identical(end, start))
})

test_that("the two generators give different draws in every sampler", {
  # Fits of easy data can agree, so each sampler is run on data with no
  # structure to find.
  noise <- with_sampler_rng("mersenne-twister", 1, {
    data.frame(
      obs = rep(seq_len(120), each = 5),
      item = paste0("i", sample.int(12, 600, replace = TRUE)),
      count = 1
    )
  })
  day <- as.Date("2031-01-01") + rep(c(0, 7), each = 60)
  one <- data.frame(obs = seq_len(120), lineage = 1L)
  runs <- list(
    fit = function(rng) lineage_fit(noise, day, rng = rng)$obs$lineage,
    variants = function(rng) {
      lineage_variants(
        one,
        noise,
        date = day,
        alpha = 20,
        carry = 5,
        evidence = 1,
        min_size = 1,
        rng = rng
      )$obs$variant
    },
    pooled = function(rng) {
      lineage_variants(
        one,
        noise,
        method = "pooled",
        alpha = 20,
        evidence = 1,
        min_size = 1,
        rng = rng
      )$obs$variant
    },
    # BHC puts such noise in one cluster, so its random subsets show only where
    # there are clusters to split.
    bhc = function(rng) {
      lineage_bhc(sim$data, exact_max = 10, rng = rng)$obs$node
    },
    ncrp = function(rng) {
      lineage_ncrp(noise, day, gamma = 50, rng = rng)$obs$path
    }
  )
  for (id in names(runs)) {
    expect_false(
      identical(runs[[id]]("mersenne-twister"), runs[[id]]("mulberry32")),
      info = id
    )
  }
})

test_that("restarts are the fits at their own seeds", {
  for (rng in sampler_rngs) {
    best <- fit_sim(seed = 7, restarts = 3, rng = rng)
    alone <- lapply(best$restarts$seed, function(s) {
      fit_sim(seed = s, rng = rng)
    })
    expect_identical(best$runs, alone)
  }
})

test_that("fits in parallel processes are those run one by one", {
  skip_on_os("windows")
  seeds <- 1:4
  serial <- lapply(seeds, function(s) fit_sim(seed = s))
  forked <- parallel::mclapply(
    seeds,
    function(s) fit_sim(seed = s),
    mc.cores = 2
  )
  expect_identical(forked, serial)

  by_cores <- lapply(1:2, function(cores) {
    lineage_variants(one_lineage, sim$data, date = date, cores = cores)
  })
  expect_identical(by_cores[[1]], by_cores[[2]])
})

test_that("an update goes on with the fit's generator, from its state", {
  early <- names(date)[date < min(date) + 21]
  is_early <- sim$data$obs %in% early
  for (rng in sampler_rngs) {
    whole <- fit_sim(rng = rng, origin = min(date))
    part <- lineage_fit(
      sim$data[is_early, ],
      date,
      sweeps = 5,
      origin = min(date),
      rng = rng
    )
    # The state survives a save, as in a fit continued in a later session.
    file <- tempfile(fileext = ".rds")
    saveRDS(part, file)
    loaded <- readRDS(file)
    unlink(file)
    updated <- lineage_update(loaded, sim$data[!is_early, ], date)
    expect_identical(updated$state, whole$state)
    expect_identical(updated$slices, whole$slices)
    expect_identical(updated$params$rng, rng)
  }
})

test_that("a fit made before the choice of generator goes on with mulberry32", {
  early <- names(date)[date < min(date) + 21]
  is_early <- sim$data$obs %in% early
  part <- lineage_fit(
    sim$data[is_early, ],
    date,
    sweeps = 5,
    origin = min(date),
    rng = "mulberry32"
  )
  old <- part
  old$params$rng <- NULL
  old$state$model_args$rng <- NULL
  expect_identical(
    lineage_update(old, sim$data[!is_early, ], date)$obs,
    lineage_update(part, sim$data[!is_early, ], date)$obs
  )
})

test_that("a seed the generator can't take is refused", {
  for (id in names(samplers)) {
    for (seed in list(-1, 1.5, NA, 2^31, 1:2, "1")) {
      expect_error(samplers[[id]](seed = seed), "`seed` must be", info = id)
    }
    expect_error(
      samplers[[id]](seed = 2^32, rng = "mulberry32"),
      "2\\^32 - 1",
      info = id
    )
  }
  expect_no_error(fit_sim(seed = 2^31 - 1))
  expect_no_error(fit_sim(seed = 2^32 - 1, rng = "mulberry32"))
  expect_error(fit_sim(rng = "nope"), "should be one of")
})

test_that("tuning leaves the session's stream as it was on every backend", {
  skip_if_not_installed("future.apply")
  backends <- c("sequential", "future")
  if (.Platform$OS.type == "unix") {
    backends <- c(backends, "multicore")
  }
  for (backend in backends) {
    for (verbose in c(FALSE, TRUE)) {
      with_session_rng(function() set.seed(3), {
        before <- .Random.seed
        suppressMessages(lineage_tune(
          sim$data,
          date,
          n = 1,
          seeds = 1,
          sweeps = 3,
          backend = backend,
          verbose = verbose
        ))
        expect_identical(.Random.seed, before, info = paste(backend, verbose))
      })
    }
  }
})

test_that("tuning passes the generator on, and does not tune it", {
  tune <- function(...) {
    lineage_tune(sim$data, date, n = 1, seeds = 1, sweeps = 3, ...)
  }
  tuned <- tune(rng = "mulberry32")
  expect_identical(tuned$recommended$rng, "mulberry32")
  refit <- tune_refit(tuned, sim$data, date)
  expect_identical(refit$current$params$rng, "mulberry32")
  expect_error(tune(space = list(rng = sampler_rngs)), "can't tune rng")
})
