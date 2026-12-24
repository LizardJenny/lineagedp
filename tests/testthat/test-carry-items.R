# A synthetic survey: two opinion types answer 12 questions; from slice 5 on, 6
# more questions are asked and 4 of the first 12 are dropped. The types do not
# change.
survey <- function(seed = 1, n = 120, slices = 8) {
  set.seed(seed)
  rows <- list()
  info <- list()
  for (t in seq_len(slices)) {
    qs <- if (t < 5) {
      sprintf("q%02d", 1:12)
    } else {
      c(sprintf("q%02d", 5:12), sprintf("n%02d", 1:6))
    }
    for (i in seq_len(n)) {
      type <- if (i <= n * 0.55) 1 else 2
      p <- if (type == 1) 0.85 else 0.15
      ans <- ifelse(stats::runif(length(qs)) < p, "yes", "no")
      id <- sprintf("s%d_%d", t, i)
      rows[[length(rows) + 1]] <- data.frame(
        obs = id,
        item = paste0(qs, "=", ans),
        count = 1
      )
      info[[length(info) + 1]] <- data.frame(
        obs = id,
        date = as.Date("2020-01-01") + 7 * (t - 1),
        type = type
      )
    }
  }
  list(data = do.call(rbind, rows), info = do.call(rbind, info))
}

test_that("carry_items = 'asked' keeps lineages through a change of item set", {
  s <- survey()
  d <- stats::setNames(s$info$date, s$info$obs)
  all <- lineage_fit(
    s$data,
    d,
    carry = 500,
    alpha = 1,
    half_life = 28,
    seed = 1
  )
  asked <- lineage_fit(
    s$data,
    d,
    carry = 500,
    alpha = 1,
    half_life = 28,
    seed = 1,
    carry_items = "asked"
  )
  late <- s$info$date >= as.Date("2020-01-29")
  # With the default the lineages of slices 1-4 do not carry on into slice 5;
  # with "asked" they do.
  early_ids <- function(f) unique(f$obs$lineage[!late])
  expect_false(any(all$obs$lineage[late] %in% early_ids(all)))
  expect_true(all(asked$obs$lineage[late] %in% early_ids(asked)))
  expect_gt(adjusted_rand(asked$obs$lineage, s$info$type), 0.9)
})

test_that("carry_items = 'asked' is deterministic and checks its arguments", {
  s <- survey(n = 60, slices = 6)
  d <- stats::setNames(s$info$date, s$info$obs)
  a <- lineage_fit(s$data, d, seed = 3, carry_items = "asked")
  b <- lineage_fit(s$data, d, seed = 3, carry_items = "asked")
  expect_identical(a$obs, b$obs)
  expect_error(lineage_fit(s$data, d, carry_items = "some"))
  expect_error(
    lineagedp:::fit_temporal(
      s$data,
      d,
      carry = 0,
      rho = 1,
      carry_items = "asked"
    ),
    "rho = 0"
  )
})

test_that("lineage_variants(carry_items = 'asked') does not cut a lineage into eras at a change of item set", {
  s <- survey(n = 200, slices = 8)
  d <- stats::setNames(s$info$date, s$info$obs)
  f <- lineage_fit(
    s$data,
    d,
    carry = 500,
    alpha = 1,
    half_life = 28,
    seed = 1,
    carry_items = "asked",
    smoothing = "all"
  )
  late <- stats::setNames(s$info$date >= as.Date("2020-01-29"), s$info$obs)
  # a variant is an era variant if all its observations fall on one side of the
  # change
  era_variants <- function(v) {
    big <- v$obs[v$obs$lineage %in% v$variants$lineage[v$variants$n >= 100], ]
    sides <- tapply(late[big$obs], paste(big$lineage, big$variant), mean)
    sum(
      sides %in%
        c(0, 1) &
        table(paste(big$lineage, big$variant))[names(sides)] >= 100
    )
  }
  # Without carry_items = "asked" about one seed in five cuts the lineage; this
  # is one of them.
  all <- lineage_variants(
    f,
    s$data,
    half_life = 28,
    min_n = 40,
    min_size = 20,
    seed = 3
  )
  asked <- lineage_variants(
    f,
    s$data,
    half_life = 28,
    min_n = 40,
    min_size = 20,
    seed = 3,
    carry_items = "asked"
  )
  expect_gt(era_variants(all), 0)
  expect_equal(era_variants(asked), 0)
})
