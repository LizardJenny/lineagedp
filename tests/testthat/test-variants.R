# lineage_variants() and promote_variants() against the JavaScript (splitBuilds and promoteBuilds), on the
# golden files made by tools/make-golden.mjs.
skip_if_not_installed("jsonlite")

read_variants_golden <- function(id) {
  g <- jsonlite::fromJSON(testthat::test_path("golden", paste0(id, ".json")), simplifyVector = FALSE)
  rows <- g$rows
  number <- function(k) vapply(rows, function(r) as.numeric(r[[k]]), 0)
  item <- vapply(rows, function(r) r[[2]], "")

  g$data <- data.frame(
    obs = as.integer(number(1)),
    item = item,
    count = number(3),
    part = ifelse(number(4) == 1, "secondary", "primary"),
    stringsAsFactors = FALSE
  )
  low <- unique(item[number(5) == 1])
  g$item_weights <- stats::setNames(rep(0.3, length(low)), low)
  g$part_weights <- c(secondary = 0.55)

  z <- unlist(g$z)
  z[z < 0] <- NA
  g$fit <- data.frame(obs = as.character(seq_along(z) - 1L), lineage = as.integer(z))
  g
}

# The JavaScript's option names, translated to the package's arguments.
variants_args <- function(opts) {
  split <- opts$split
  args <- list(
    min_n = opts$min %||% 40,
    alpha = split$splitAlpha %||% 0.5,
    carry = split$splitTight %||% 50,
    init = split$splitInit %||% 4,
    sweeps = split$splitSweeps %||% 30,
    min_size = split$minClusterSize %||% 5,
    evidence = split$evidence %||% 0.25,
    seed = opts$seed %||% 1
  )
  args
}
promote_args <- function(opts) {
  list(min_n = opts$nmin %||% 100, signature = opts$sig %||% 5, hi = opts$hi %||% 0.75,
       lo = opts$lo %||% 0.15)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

check_variants <- function(id) {
  g <- read_variants_golden(id)
  b <- do.call(lineage_variants, c(list(g$fit, g$data, g$item_weights, g$part_weights),
                                 variants_args(g$opts)))

  # Same lineages split, in the same order.
  expect_identical(b$params$split, as.integer(unlist(g$lineages)))

  # Same variants, numbered the same way (biggest first).
  for (li in seq_along(g$builds)) {
    k <- b$params$split[li]
    js <- g$builds[[li]]
    in_k <- b$obs$lineage %in% k
    expect_equal(max(b$obs$variant[in_k]), length(js))
    for (j in seq_along(js)) {
      ours <- sort(as.integer(b$obs$obs[in_k & b$obs$variant == j]))
      expect_identical(ours, sort(as.integer(unlist(js[[j]]))))
    }
  }

  # Same promotions, with the same signature items.
  p <- do.call(promote_variants, c(list(b, g$data, g$item_weights, g$part_weights), promote_args(g$opts)))
  js_z <- unlist(g$promoted)
  js_z[js_z < 0] <- NA
  expect_identical(p$obs$lineage, as.integer(js_z))

  expect_equal(nrow(p$offshoots), length(g$offshoots))
  for (o in seq_along(g$offshoots)) {
    js <- g$offshoots[[o]]
    expect_equal(p$offshoots$lineage[o], js$id)
    expect_equal(p$offshoots$parent[o], js$parent)
    expect_equal(p$offshoots$n[o], js$n)
    for (side in c("signature", "parent_signature")) {
      js_side <- if (side == "signature") js$own else js$parentOwn
      ours <- p$offshoots[[side]][[o]]
      expect_identical(ours$item, vapply(js_side, function(x) x[[1]], ""))
      expect_equal(round(ours$share, 2), vapply(js_side, function(x) x[[2]], 0))
      expect_equal(round(ours$share_other, 2), vapply(js_side, function(x) x[[3]], 0))
    }
  }
  invisible(list(variants = b, promoted = p))
}

test_that("variants of a temporal fit match the JavaScript", {
  check_variants("variants-names")
})

test_that("a lineage with two distinct variants is split and promoted, as in the JavaScript", {
  r <- check_variants("variants-shells")
  expect_equal(nrow(r$promoted$offshoots), 1)
})

test_that("other settings match", {
  check_variants("variants-settings")
})

test_that("variants that differ only in copy counts are not promoted", {
  one <- function(o, own, qty) {
    data.frame(obs = o, item = c(sprintf("shell %d", 1:9), own), count = c(rep(4, 9), rep(qty, 6)))
  }
  a <- sprintf("a %d", 1:6)
  data <- do.call(rbind, c(lapply(1:150, function(o) one(o, a, 4)), lapply(151:270, function(o) one(o, a, 1))))
  lin <- data.frame(obs = as.character(1:270), lineage = 1L)
  b <- lineage_variants(lin, data)
  p <- promote_variants(b, data)
  expect_equal(nrow(p$offshoots), 0)
  expect_true(all(p$obs$lineage == 1))
})

test_that("bad input is refused", {
  expect_error(lineage_variants(list(), data.frame(obs = 1, item = "x", count = 1)), "lineage")
  expect_error(promote_variants(list(), data.frame()), "lineage_variants")
})
