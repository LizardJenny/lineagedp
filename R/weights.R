# Weights are named numeric vectors: item (or part) -> multiplier. Anything not
# named gets 1.

check_weights <- function(w, what) {
  if (is.null(w)) {
    return(NULL)
  }

  well_named <- !is.null(names(w)) && !anyNA(names(w)) && all(names(w) != "")
  if (!(is.numeric(w) && well_named && all(is.finite(w)) && all(w >= 0))) {
    stop(
      "`",
      what,
      "` must be a named vector of non-negative numbers",
      call. = FALSE
    )
  }
  if (anyDuplicated(names(w))) {
    stop("`", what, "` names each entry once", call. = FALSE)
  }
  w
}

# A part weight named for a part that is not in the data is most likely a typo
# ("sideboard" for "side"), and would otherwise be dropped without a word. Item
# weights often come from a list longer than the data (every land in the game),
# so they only warn when none of their items is in the data.
warn_unknown_weights <- function(
  data,
  item_weights = NULL,
  part_weights = NULL
) {
  if (!is.data.frame(data) || !("item" %in% names(data))) {
    return(invisible())
  }
  quoted <- function(x) {
    shown <- paste0("\"", utils::head(x, 5), "\"", collapse = ", ")
    if (length(x) > 5) paste0(shown, ", ...") else shown
  }
  if (
    !is.null(names(item_weights)) &&
      length(item_weights) > 0 &&
      !any(names(item_weights) %in% as.character(data$item))
  ) {
    warning(
      "none of the items named in `item_weights` is in `data`: ",
      quoted(names(item_weights)),
      call. = FALSE
    )
  }
  if (!is.null(names(part_weights))) {
    bad <- setdiff(names(part_weights), unique(row_parts(data)))
    if (length(bad) > 0) {
      warning(
        "`part_weights` names ",
        length(bad),
        if (length(bad) > 1) " parts" else " part",
        " not in `data`: ",
        quoted(bad),
        call. = FALSE
      )
    }
  }
  invisible()
}

# Weighted copies on each row: count x part weight x item weight.
#
# The multiplication order matters for reproducing older fits to the last bit,
# so leave it as is.
row_weights <- function(data, item_weights = NULL, part_weights = NULL) {
  part <- row_parts(data)
  item <- as.character(data$item)
  part_w <- lookup_weight(part, part_weights)
  item_w <- lookup_weight(item, item_weights)
  as.numeric(data$count) * part_w * item_w
}

# The weight of each key, 1 for keys not named. Same values as unname(ifelse(key
# %in% names(weights), weights[key], 1)), with one match() instead of ifelse()
# and a lookup by name, which took most of the R time of a fit on a million
# rows. A key that is NA or "" matches no name under `[`, so where %in% finds it
# among the names the value was NA, and still is.
lookup_weight <- function(key, weights) {
  if (is.null(weights)) {
    return(rep(1, length(key)))
  }
  m <- match(key, names(weights))
  out <- rep(1, length(key))
  hit <- !is.na(m)
  out[hit] <- weights[m[hit]]
  out[hit & (is.na(key) | key == "")] <- NA
  out
}

# Data without a `part` column is all one part. The empty string keeps the token
# keys short.
row_parts <- function(data) {
  if ("part" %in% names(data)) as.character(data$part) else rep("", nrow(data))
}
