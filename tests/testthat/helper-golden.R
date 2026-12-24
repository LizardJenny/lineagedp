# Golden fits: made-up decklists fitted by the JavaScript model that produced
# the paper's results (see tools/make-golden.mjs). The package must reproduce
# its lineages exactly for the same seed, with rng = "mulberry32".

read_golden <- function(id) {
  path <- testthat::test_path("golden", paste0(id, ".json"))
  g <- jsonlite::fromJSON(path, simplifyVector = FALSE)

  # Each row is [observation, item, count, in secondary part (1/0), low-weight
  # item (1/0)].
  rows <- g$rows
  number <- function(k) vapply(rows, function(r) as.numeric(r[[k]]), 0)

  item <- vapply(rows, function(r) r[[2]], "")
  secondary <- number(4) == 1
  low <- number(5) == 1

  g$data <- data.frame(
    obs = as.integer(number(1)),
    item = item,
    count = number(3),
    part = ifelse(secondary, "secondary", "primary"),
    stringsAsFactors = FALSE
  )

  # The JavaScript's card-game weights: a land copy counts 0.3, a sideboard copy
  # 0.55.
  low_items <- unique(item[low])
  g$item_weights <- stats::setNames(rep(0.3, length(low_items)), low_items)
  g$part_weights <- c(secondary = 0.55)

  g$date <- unlist(g$date)
  g$name <- unlist(g$name)
  g$z <- unlist(g$z)
  g$slice <- unlist(g$slice)
  g
}

# JSON null -> NA
num <- function(x) {
  vapply(x, function(v) if (is.null(v)) NA_real_ else as.numeric(v), 0)
}
