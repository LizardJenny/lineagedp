# Weights are named numeric vectors: item (or part) -> multiplier. Anything not named gets 1.

check_weights <- function(w, what) {
  if (is.null(w)) return(NULL)

  well_named <- !is.null(names(w)) && !anyNA(names(w)) && all(names(w) != "")
  if (!(is.numeric(w) && well_named && all(is.finite(w)) && all(w >= 0))) {
    stop("`", what, "` must be a named vector of non-negative numbers", call. = FALSE)
  }
  if (anyDuplicated(names(w))) {
    stop("`", what, "` names each entry once", call. = FALSE)
  }
  w
}

# Weighted copies on each row: count x part weight x item weight.
#
# The multiplication order matters for reproducing older fits to the last bit, so leave it as is.
row_weights <- function(data, item_weights = NULL, part_weights = NULL) {
  part <- row_parts(data)
  item <- as.character(data$item)
  part_w <- lookup_weight(part, part_weights)
  item_w <- lookup_weight(item, item_weights)
  as.numeric(data$count) * part_w * item_w
}

lookup_weight <- function(key, weights) {
  if (is.null(weights)) return(rep(1, length(key)))
  unname(ifelse(key %in% names(weights), weights[key], 1))
}

# Data without a `part` column is all one part. The empty string keeps the token keys short.
row_parts <- function(data) {
  if ("part" %in% names(data)) as.character(data$part) else rep("", nrow(data))
}
