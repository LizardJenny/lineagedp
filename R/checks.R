# Small helpers for argument checks. Each predicate is TRUE only for a single
# finite number (or a single TRUE or FALSE), so a check reads as one line.

is_number <- function(x) {
  is.numeric(x) && length(x) == 1 && is.finite(x)
}

is_whole <- function(x) {
  is_number(x) && x == floor(x)
}

is_flag <- function(x) {
  isTRUE(x) || isFALSE(x)
}

# Stops with the message pasted from `...` unless `ok` is TRUE.
stop_unless <- function(ok, ...) {
  if (!ok) {
    stop(..., call. = FALSE)
  }
}

# Stops unless every entry of `values` (a named list) is one positive number.
check_positive <- function(values) {
  for (arg in names(values)) {
    value <- values[[arg]]
    stop_unless(
      is_number(value) && value > 0,
      "`",
      arg,
      "` must be one positive number"
    )
  }
}
