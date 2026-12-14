#' lineagedp: lineages over time with a temporal Dirichlet process mixture
#'
#' A temporal Dirichlet process mixture for dated observations of counted items.
#' See [lineage_fit()].
#'
#' @useDynLib lineagedp, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats setNames
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' lineages(fit)
#' # The vignette walks through a fit step by step: vignette("lineagedp")
#' @keywords internal
"_PACKAGE"
