#' Measure how often names are right
#'
#' On a calibration period with known truth, measures how often an observation's
#' name is its lineage's own name: the accuracy that [lineage_fit()]'s
#' `label_accuracy` builds into the name prior. The result can be passed to
#' [lineage_fit()] as it is.
#'
#' @section What is measured:
#' Each true lineage has an own name: its true name (`own = "truth"`, when
#' `truth` holds names from the same list as `label`), or the name its
#' observations carry most often (`own = "plurality"`, when `truth` is only an
#' id, such as a calibration fit's lineages). Every name in an observation's bag
#' counts once. For each lineage, `hits` of its `n` names are its own name.
#'
#' `accuracy` and `strength` are fitted to these counts by maximum likelihood
#' under a beta-binomial: each lineage's own-name share is drawn from a beta
#' with mean `accuracy` and total `strength`. This is the own-name share under
#' [lineage_fit()]'s prior (a Dirichlet with mean `accuracy` on the own name and
#' total `strength` has exactly that beta as its own-name margin), so the two
#' numbers are the prior's, estimated from data (empirical Bayes). A high
#' `strength` means lineages differ little in how often they are named right; a
#' low one, a lot. With no spread beyond chance, `strength` stops at its cap of
#' 1e6, and each lineage's name mix then keeps to `accuracy` almost exactly.
#' Plurality own names are chosen to match the most names, so they overstate
#' accuracy a little, most for lineages with few observations.
#'
#' Per name: `by_name` pools the lineages whose own name it is and shrinks their
#' share towards `accuracy` with weight `strength` (the posterior mean). With
#' `by_name = TRUE` these go into the prior too, for the names with at least
#' `min_n` names counted; the rest take `accuracy`.
#'
#' @param label The names, laid out as in [lineage_fit()]: a vector (one name or
#'   `NA` each) or a list of bags. Or a `lineage_fit`: its names, and by default
#'   its lineages as `truth`.
#' @param truth The true lineage of each observation, in the same order. `NA`
#'   leaves an observation out.
#' @param own How a lineage's own name is set: `"truth"` (its true name) or
#'   `"plurality"` (its most common name; ties go alphabetically). `NULL`:
#'   `"truth"` if `truth` is character, `"plurality"` otherwise.
#' @param by_name Use per-name accuracies in the prior (see above).
#' @param min_n Names counted for a name's own accuracy to be used with
#'   `by_name`.
#'
#' @return An object of class `label_accuracy`, a list with `accuracy`,
#'   `strength`, `pooled` (all hits over all names, unweighted by lineage),
#'   `lineages` (one row per true lineage: `truth`, `own`, `n`, `hits`),
#'   `by_name` (one row per own name: `name`, `lineages`, `n`, `hits`, `share`,
#'   `shrunk`), `confusion` (one row per own name and name carried: `own`,
#'   `name`, `n`, `share` of the own name's names) and `prior`, the value
#'   [lineage_fit()] reads (one unnamed accuracy, plus named ones with
#'   `by_name`).
#'
#' @seealso [lineage_fit()], whose Label accuracy section describes the prior.
#'
#' @examples
#' sim <- simulate_lineages(
#'   weeks = 8,
#'   obs_per_week = 30,
#'   mislabelled = 0.15,
#'   seed = 1
#' )
#' acc <- label_accuracy(sim$info$label, sim$info$lineage, own = "truth")
#' acc
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   label_accuracy = acc
#' )
#' @export
label_accuracy <- function(
  label,
  truth = NULL,
  own = NULL,
  by_name = FALSE,
  min_n = 20
) {
  if (inherits(label, "lineage_fit")) {
    if (is.null(truth)) {
      truth <- label$obs$lineage
    }
    lab <- label$obs$label
    label <- lapply(
      strsplit(ifelse(is.na(lab), "", lab), "|", fixed = TRUE),
      function(b) b[b != ""]
    )
  }
  if (is.null(truth)) {
    stop("`truth` is needed unless `label` is a lineage_fit", call. = FALSE)
  }
  if (length(truth) != length(label)) {
    stop(
      "`label` and `truth` must have one entry per observation each",
      call. = FALSE
    )
  }
  if (is.null(own)) {
    own <- if (is.character(truth)) "truth" else "plurality"
  }
  own <- match.arg(own, c("truth", "plurality"))
  if (!(isTRUE(by_name) || isFALSE(by_name))) {
    stop("`by_name` must be TRUE or FALSE", call. = FALSE)
  }

  bags <- if (is.list(label)) {
    lapply(label, function(b) {
      b <- trimws(as.character(unlist(b)))
      unique(b[!is.na(b) & b != ""])
    })
  } else {
    b <- trimws(as.character(label))
    lapply(b, function(x) if (is.na(x) || x == "") character(0) else x)
  }
  keep <- !is.na(truth) & lengths(bags) > 0
  if (!any(keep)) {
    stop("no observation has both a name and a truth", call. = FALSE)
  }
  tr <- as.character(truth)[keep]
  bags <- bags[keep]
  pairs <- data.frame(
    truth = rep(tr, lengths(bags)),
    name = unlist(bags),
    stringsAsFactors = FALSE
  )

  groups <- split(pairs$name, pairs$truth)
  own_of <- vapply(
    names(groups),
    function(g) {
      if (own == "truth") {
        return(g)
      }
      tab <- table(groups[[g]])
      best <- names(tab)[tab == max(tab)]
      sort(best, method = "radix")[1]
    },
    ""
  )
  lin <- data.frame(
    truth = names(groups),
    own = unname(own_of),
    n = unname(lengths(groups)),
    hits = unname(vapply(
      names(groups),
      function(g) sum(groups[[g]] == own_of[[g]]),
      0L
    )),
    stringsAsFactors = FALSE
  )

  est <- fit_beta_binomial(lin$hits, lin$n)

  by <- split(lin, lin$own)
  per_name <- data.frame(
    name = names(by),
    lineages = unname(vapply(by, nrow, 0L)),
    n = unname(vapply(by, function(d) sum(d$n), 0)),
    hits = unname(vapply(by, function(d) sum(d$hits), 0)),
    stringsAsFactors = FALSE
  )
  per_name$share <- per_name$hits / per_name$n
  per_name$shrunk <- (per_name$hits + est$strength * est$accuracy) /
    (per_name$n + est$strength)
  per_name <- per_name[order(-per_name$n, per_name$name, method = "radix"), ]
  rownames(per_name) <- NULL

  pairs$own <- unname(own_of[pairs$truth])
  conf <- stats::aggregate(
    list(n = rep(1L, nrow(pairs))),
    pairs[c("own", "name")],
    sum
  )
  conf$share <- conf$n / stats::ave(conf$n, conf$own, FUN = sum)
  conf <- conf[order(conf$own, -conf$n, conf$name, method = "radix"), ]
  rownames(conf) <- NULL

  prior <- est$accuracy
  if (by_name) {
    use <- per_name[per_name$n >= min_n, ]
    prior <- c(prior, stats::setNames(use$shrunk, use$name))
  }

  structure(
    list(
      accuracy = est$accuracy,
      strength = est$strength,
      pooled = sum(lin$hits) / sum(lin$n),
      own = own,
      lineages = lin,
      by_name = per_name,
      confusion = conf,
      prior = prior
    ),
    class = "label_accuracy"
  )
}

# Maximum likelihood mean and total of a beta-binomial for hits out of n per
# group. With no spread between groups beyond the binomial's, the total runs off
# to infinity; it is capped at 1e6.
fit_beta_binomial <- function(x, n) {
  pooled <- sum(x) / sum(n)
  if (pooled <= 0 || pooled >= 1) {
    stop(
      "every name is ",
      if (pooled <= 0) "wrong" else "right",
      ": the accuracy must be above 0 and below 1 to fit",
      call. = FALSE
    )
  }
  nll <- function(par) {
    p <- stats::plogis(par[1])
    s <- exp(par[2])
    -sum(lbeta(x + p * s, n - x + (1 - p) * s) - lbeta(p * s, (1 - p) * s))
  }
  opt <- stats::optim(
    c(stats::qlogis(pooled), log(10)),
    nll,
    method = "L-BFGS-B",
    lower = c(-20, log(1e-3)),
    upper = c(20, log(1e6))
  )
  list(accuracy = stats::plogis(opt$par[1]), strength = exp(opt$par[2]))
}

#' @export
print.label_accuracy <- function(x, ...) {
  cat(
    "Name accuracy (",
    x$own,
    " own names), from ",
    nrow(x$lineages),
    " lineages and ",
    sum(x$lineages$n),
    " names\n",
    sep = ""
  )
  cat(sprintf(
    "  accuracy %.3f, strength %.3g (pooled share %.3f)\n",
    x$accuracy,
    x$strength,
    x$pooled
  ))
  if (length(x$prior) > 1) {
    cat("  per-name accuracies for", length(x$prior) - 1, "names\n")
  }
  top <- utils::head(x$by_name, 5)
  if (nrow(top)) {
    cat(
      "  most named:",
      paste(
        sprintf("%s %.2f (n %d)", top$name, top$share, as.integer(top$n)),
        collapse = ", "
      ),
      "\n"
    )
  }
  invisible(x)
}
