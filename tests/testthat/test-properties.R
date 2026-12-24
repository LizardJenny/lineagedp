# Properties of the fit on simulated data: things that should hold whatever the
# exact draws.

sim <- simulate_lineages(
  weeks = 10,
  obs_per_week = 30,
  births = c(4, 7),
  offshoots = NULL,
  seed = 2
)

# Fit the simulated data with its own weights. Arguments in ... override or add
# to the defaults.
fit_sim <- function(
  data = sim$data,
  date = sim$info$date,
  label = sim$info$label,
  ...
) {
  lineage_fit(
    data,
    date,
    label,
    item_weights = sim$item_weights,
    part_weights = sim$part_weights,
    ...
  )
}

fit0 <- fit_sim()

test_that("the same seed gives the same fit, another seed a close one", {
  again <- fit_sim()
  expect_identical(again$obs, fit0$obs)

  other <- fit_sim(seed = 2)
  expect_gt(adjusted_rand(other$obs$lineage, fit0$obs$lineage), 0.9)
})

test_that("the planted lineages are recovered", {
  expect_gt(adjusted_rand(fit0$obs$lineage, sim$info$lineage), 0.9)
  expect_true(all(unique(sim$info$lineage) %in% lineages(fit0)$label))
})

test_that("shifting every date leaves the lineages unchanged", {
  later <- fit_sim(date = sim$info$date + 400)
  expect_identical(later$obs$lineage, fit0$obs$lineage)
})

test_that("dates and labels can be named by observation id, in any order", {
  o <- rev(seq_len(nrow(sim$info)))
  dates <- stats::setNames(sim$info$date, sim$info$obs)[o]
  labels <- stats::setNames(sim$info$label, sim$info$obs)[o]

  named <- fit_sim(date = dates, label = labels)
  expect_identical(named$obs$lineage, fit0$obs$lineage)
})

test_that("empty weeks are slices with no observations, and lineages survive them", {
  day <- format(sim$info$date, "%Y-%m-%d")
  keep <- !(day >= "2031-12-01" & day < "2031-12-08") # drop week 5
  info <- sim$info[keep, ]
  data <- sim$data[sim$data$obs %in% info$obs, ]

  fit <- fit_sim(data = data, date = info$date, label = info$label)
  expect_equal(fit$slices$n[5], 0)
  expect_equal(nrow(fit$slices), 10)
  expect_gt(adjusted_rand(fit$obs$lineage, info$lineage), 0.9)
})

test_that("a single observation is a lineage of one and its lineage closes", {
  one <- data.frame(obs = "a", item = c("x", "y"), count = c(4, 2))
  fit <- lineage_fit(one, "2031-01-01")
  expect_identical(fit$obs$lineage, 1L)

  two <- rbind(one, data.frame(obs = "b", item = c("x", "y"), count = c(4, 2)))

  # Five months apart: the first lineage has long decayed below min_mass and
  # closed.
  far <- lineage_fit(two, c("2031-01-01", "2031-06-01"))
  expect_identical(far$obs$lineage, c(1L, 2L))

  # A week apart: the same items, so the second joins the first (with
  # probability 0.84; it does at this seed).
  near <- lineage_fit(two, c("2031-01-01", "2031-01-09"), seed = 2)
  expect_identical(near$obs$lineage, c(1L, 1L))
})

test_that("flux windows are the slices starting within flux_days of a date, also across a year", {
  fit <- lineage_fit(
    sim$data,
    sim$info$date,
    sim$info$label,
    flux_dates = "2031-12-30",
    flux_days = 14
  )
  flux_starts <- as.character(fit$slices$from[fit$slices$flux])
  expect_identical(flux_starts, c("2031-12-29", "2032-01-05"))

  # A flux date after the data changes nothing.
  none <- fit_sim(flux_dates = "2040-01-01")
  expect_false(any(none$slices$flux))
  expect_identical(none$obs$lineage, fit0$obs$lineage)
})

test_that("origin lines slices up with a chosen date, and the default is the earliest date", {
  # The simulated data starts on a Monday, so any Monday reproduces the default
  # exactly.
  expect_identical(weekdays(min(sim$info$date)), "Monday")
  monday <- fit_sim(origin = "2031-10-06")
  expect_identical(monday$obs, fit0$obs)
  expect_identical(monday$slices, fit0$slices)
  expect_identical(monday$clusters, fit0$clusters)
  expect_null(fit0$params$origin)

  # Thursday weeks: the first slice starts on the Thursday before the data,
  # nothing is dropped.
  thursday <- fit_sim(origin = as.Date("2031-11-06"))
  expect_identical(thursday$slices$from[1], as.Date("2031-10-30"))
  expect_true(all(weekdays(thursday$slices$from) == "Thursday"))
  expect_equal(nrow(thursday$slices), 11)
  expect_equal(sum(thursday$slices$n), nrow(sim$info))
  expected_slice <- as.integer(floor(
    as.numeric(sim$info$date - as.Date("2031-10-30")) / 7
  )) +
    1L
  expect_identical(thursday$obs$slice, expected_slice)
  expect_identical(thursday$params$origin, as.Date("2031-11-06"))

  # Only the alignment matters: a Thursday before, inside or after the data
  # gives the same fit.
  before <- fit_sim(origin = "2030-01-03")
  after <- fit_sim(origin = "2040-02-02")
  expect_identical(before$obs, thursday$obs)
  expect_identical(after$obs, thursday$obs)

  # The lineages are still recovered.
  expect_gt(adjusted_rand(thursday$obs$lineage, sim$info$lineage), 0.9)

  # Flux windows follow the new slice starts.
  flux <- fit_sim(
    origin = "2031-11-06",
    flux_dates = "2031-12-30",
    flux_days = 14
  )
  expect_identical(
    as.character(flux$slices$from[flux$slices$flux]),
    c("2031-12-25", "2032-01-01", "2032-01-08")
  )
})

test_that("held-out observations are left out and scored", {
  hold <- seq_len(nrow(sim$info)) %% 5 == 0
  fit <- fit_sim(holdout = hold)

  expect_true(all(is.na(fit$obs$lineage[hold])))
  expect_false(anyNA(fit$obs$lineage[!hold]))
  expect_equal(nrow(fit$heldout), sum(hold))
  expect_true(all(is.finite(fit$heldout$ahead)) && all(fit$heldout$ahead < 0))
  # Having seen the rest of its slice should not make an observation much less
  # likely.
  expect_gt(mean(fit$heldout$within), mean(fit$heldout$ahead) - 1)
})

test_that("bad input is refused with a clear message", {
  expect_error(
    lineage_fit(sim$data[, c("obs", "item")], sim$info$date),
    "count"
  )
  expect_error(
    lineage_fit(sim$data, sim$info$date[-1]),
    "one entry per observation"
  )

  d <- as.character(sim$info$date)
  d[3] <- NA
  expect_error(lineage_fit(sim$data, d), "needs a date")

  expect_error(
    lineage_fit(sim$data, sim$info$date, flux_dates = "soon"),
    "flux_dates|YYYY"
  )
  expect_error(lineage_fit(sim$data, sim$info$date, carry = -1), "carry")
  expect_error(lineage_fit(sim$data, sim$info$date, seed = 1.5), "seed")
  expect_error(
    lineage_fit(sim$data, sim$info$date, origin = "monday"),
    "origin"
  )
  expect_error(
    lineage_fit(
      sim$data,
      sim$info$date,
      origin = c("2031-11-03", "2031-11-04")
    ),
    "origin"
  )
  expect_error(lineage_fit(sim$data, sim$info$date, origin = NA), "origin")
})

test_that("summaries agree with the fit", {
  expect_equal(sum(lineages(fit0)$n), nrow(sim$info))

  s <- lineage_shares(fit0)
  expect_equal(unname(rowSums(s)), rep(1, nrow(fit0$slices)))

  expect_equal(adjusted_rand(c(1, 1, 2, 2), c("a", "a", "b", "b")), 1)
  expect_lt(abs(adjusted_rand(rep(1:2, 50), rep(1:2, each = 50))), 0.05)

  truth <- sim$info$lineage[match(sim$data$obs, sim$info$obs)]
  m <- item_mix(sim$data, truth, sim$item_weights, sim$part_weights)
  expect_equal(unname(rowSums(m)), rep(1, nrow(m)))
  expect_identical(hellinger(m[1, ], m[1, ]), 0)
  expect_equal(
    hellinger(m[1, ], m[2, ]),
    sqrt(max(0, 1 - sum(sqrt(m[1, ] * m[2, ]))))
  )
  expect_gt(hellinger(m[1, ], m[2, ]), 0.5)

  a <- lineage_seeds(
    sim$data,
    sim$info$date,
    sim$info$label,
    seeds = 1:2
  )$agreement
  expect_equal(dim(a), c(2L, 2L))
})

test_that("item and part weights are the only domain setup, and names do not matter", {
  # The model only sees which tokens are equal, so relabelling items and parts
  # consistently must give the same fit.
  d <- sim$data
  d$item <- paste0("feature-", match(d$item, unique(d$item)))
  d$part <- ifelse(d$part == "secondary", "dev", "runtime")
  low <- unique(d$item[sim$data$item %in% names(sim$item_weights)])

  again <- lineage_fit(
    d,
    sim$info$date,
    sim$info$label,
    item_weights = stats::setNames(rep(0.3, length(low)), low),
    part_weights = c(dev = 0.55)
  )
  expect_identical(again$obs$lineage, fit0$obs$lineage)

  # With no part column every row is in one part, and a weight of 1 (or a weight
  # for a part that isn't there) changes nothing.
  one <- sim$data[sim$data$part == "primary", c("obs", "item", "count")]
  plain <- lineage_fit(one, sim$info$date, sim$info$label)
  # Both weights name things not in `one`, which warns (see
  # test-input-checks.R).
  weighted <- suppressWarnings(lineage_fit(
    one,
    sim$info$date,
    sim$info$label,
    item_weights = c("Item 001" = 1),
    part_weights = c(x = 2)
  ))
  expect_identical(plain$obs$lineage, weighted$obs$lineage)

  expect_error(
    lineage_fit(sim$data, sim$info$date, item_weights = 0.3),
    "item_weights"
  )
  expect_error(
    lineage_fit(sim$data, sim$info$date, part_weights = c(secondary = -1)),
    "part_weights"
  )
})

test_that("the package holds no real card names, deck names or player ids", {
  # The simulator's items are "Item nnn" / "Base nn". The golden files come from
  # the JavaScript's own simulator, whose cards are "Card nnn" / "Land nn" and
  # decks "Deck X".
  expect_true(all(grepl(
    "^(Item [0-9]{3}|Base [0-9]{2})$",
    unique(sim$data$item)
  )))

  fit_fields <- c(
    "opts",
    "rows",
    "date",
    "name",
    "truth",
    "holdout",
    "z",
    "slice",
    "flux",
    "heldout"
  )
  variant_fields <- c(
    "opts",
    "rows",
    "z",
    "lineages",
    "builds",
    "promoted",
    "offshoots"
  )
  temporal_fields <- c("opts", "rows", "date", "z", "lineages", "builds")
  merge_fields <- c(
    "opts",
    "rows",
    "date",
    "name",
    "truth",
    "z",
    "zMerged",
    "slice",
    "merges"
  )
  split_fields <- c(
    "opts",
    "rows",
    "date",
    "name",
    "truth",
    "build",
    "z",
    "slice",
    "splitMerge"
  )
  group_fields <- c("opts", "rows", "date", "name", "truth", "z", "slice")
  for (f in list.files(test_path("golden"), full.names = TRUE)) {
    g <- jsonlite::fromJSON(f, simplifyVector = FALSE)
    cards <- unique(vapply(g$rows, function(r) r[[2]], ""))
    expect_true(all(grepl("^(Card [0-9]{3}|Land [0-9]{2})$", cards)))
    expect_true(all(grepl("^(Deck [A-G])?$", unique(unlist(g$name)))))
    fields <- if (startsWith(basename(f), "merge-")) {
      merge_fields
    } else if (startsWith(basename(f), "split-")) {
      split_fields
    } else if (startsWith(basename(f), "group-")) {
      group_fields
    } else if (startsWith(basename(f), "variants-temporal-")) {
      temporal_fields
    } else if (startsWith(basename(f), "variants-")) {
      variant_fields
    } else {
      fit_fields
    }
    expect_setequal(names(g), fields)
  }
})
