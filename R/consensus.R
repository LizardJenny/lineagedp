#' Consensus of lineage trees grown with different seeds
#'
#' One [lineage_tree()] run is noisy below the lineage: a different `seed` can
#' split a lineage differently, even though the lineage level (which comes from
#' the fit) never moves. `tree_consensus()` combines many runs on the same fit
#' into one tree.
#'
#' @section How the consensus is cut:
#' Inside each lineage, the tree is cut from the top down. At depth `d`, two
#' observations are counted together in a run when they share their depth-`d`
#' node there. An observation that ends in an inner node shares that node with
#' the node's other remaining observations. The *co-association* of two
#' observations is the share of runs that count them together. Each consensus
#' node is split by average-linkage clustering on `1 - co-association`, cut at
#' `1 - cut`, so with `cut = 0.5` two groups stay together when, on average, at
#' least half the runs put their observations together. Groups under `min_size`
#' stay with the node. A node with a single group left is not split. Each group
#' is then split again, one level deeper, until no node splits or the runs'
#' deepest level is reached. Children are numbered biggest first.
#'
#' Observations with the same node in every run are clustered as one item
#' weighted by their number, which gives the same average linkage with far less
#' memory. Ties are broken in a fixed order (observations and runs sorted), so
#' the consensus does not depend on the order the trees or their observations
#' come in.
#'
#' @param trees A list of two or more `lineage_tree`s from [lineage_tree()],
#'   grown on the same fit (for example with `seed = 1:20`).
#' @param cut Share of runs (averaged over pairs, by average linkage) that must
#'   put two groups together for the consensus to keep them together.
#' @param min_size Smallest consensus child. By default, the trees' own
#'   `min_size`.
#'
#' @return A `tree_consensus`: a list with `obs` (a data frame with `obs`,
#'   `lineage`, `depth` and `path`, laid out like a tree's `obs`), `runs` (the
#'   number of trees) and `params`. [tree_cut()] cuts it at any depth.
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' trees <- lapply(1:3, function(s) {
#'   lineage_tree(
#'     fit,
#'     sim$data,
#'     sim$item_weights,
#'     sim$part_weights,
#'     max_depth = 2,
#'     seed = s
#'   )
#' })
#' cons <- tree_consensus(trees)
#' head(tree_cut(cons, 1))
#' @export
tree_consensus <- function(trees, cut = 0.5, min_size = NULL) {
  if (
    !(is.list(trees) &&
      length(trees) >= 2 &&
      all(vapply(trees, inherits, TRUE, "lineage_tree")))
  ) {
    stop(
      "`trees` must be a list of two or more lineage_tree objects",
      call. = FALSE
    )
  }
  ids <- trees[[1]]$obs$obs
  lineage <- trees[[1]]$obs$lineage
  for (tr in trees[-1]) {
    o <- tr$obs[match(ids, tr$obs$obs), ]
    if (
      length(tr$obs$obs) != length(ids) ||
        anyNA(o$obs) ||
        !identical(is.na(o$lineage), is.na(lineage)) ||
        any(o$lineage != lineage, na.rm = TRUE)
    ) {
      stop(
        "all `trees` must be grown on the same fit (same observations and ",
        "lineages)",
        call. = FALSE
      )
    }
  }
  p1 <- trees[[1]]$params
  if (is.null(min_size)) {
    min_size <- p1$min_size
  }
  if (!(is.numeric(cut) && length(cut) == 1 && cut > 0 && cut < 1)) {
    stop("`cut` must be a number between 0 and 1", call. = FALSE)
  }
  if (!(is.numeric(min_size) && length(min_size) == 1 && min_size >= 1)) {
    stop("`min_size` must be one number, 1 or more", call. = FALSE)
  }

  # Work in a fixed order of observations (sorted ids), so that the order they
  # come in can't break a tie; the result is put back in the first tree's order
  # at the end.
  shown <- ids
  ids <- sort(ids, method = "radix")
  lineage <- lineage[match(ids, shown)]

  # One column of paths per run, one row per observation.
  paths <- vapply(
    trees,
    function(tr) as.character(tr$obs$path[match(ids, tr$obs$obs)]),
    character(length(ids))
  )
  if (length(ids) == 1) {
    paths <- matrix(paths, nrow = 1)
  }
  parts <- strsplit(ifelse(is.na(paths), "", paths), ".", fixed = TRUE)
  dim(parts) <- dim(paths)
  max_level <- max(lengths(parts))
  at_depth <- function(rows, d) {
    # d counts levels, 1 = lineage
    out <- vapply(
      parts[rows, , drop = FALSE],
      function(p) paste(p[seq_len(min(d, length(p)))], collapse = "."),
      ""
    )
    matrix(out, nrow = length(rows))
  }

  path <- ifelse(is.na(lineage), NA_character_, as.character(lineage))
  split_node <- function(rows, node, d) {
    if (length(rows) < 2 * min_size || d > max_level) {
      return(invisible())
    }
    lab <- at_depth(rows, d)
    # Observations with the same node in every run (the same pattern) have the
    # same co-association with everyone, so the co-association is taken between
    # distinct patterns. Patterns are sorted, so ties in the clustering (common
    # with few runs, as co-associations are multiples of 1 / runs) are broken
    # the same way whatever order the observations come in. Average linkage on
    # the patterns, each weighted by its number of observations (hclust's
    # `members`), merges as average linkage on the observations does once each
    # pattern's identical copies have merged at height 0. The cut is the same,
    # and the memory is patterns^2 rather than observations^2. Runs are put in a
    # fixed order (by their own labels) first, so the order the trees are given
    # in doesn't change the sort either.
    lab <- lab[,
      order(apply(lab, 2, paste, collapse = "\r"), method = "radix"),
      drop = FALSE
    ]
    key <- do.call(
      paste,
      c(lapply(seq_len(ncol(lab)), function(r) lab[, r]), sep = "\r")
    )
    patterns <- sort(unique(key), method = "radix")
    pat <- match(key, patterns)
    if (length(patterns) == 1) {
      return(invisible())
    }
    plab <- lab[match(patterns, key), , drop = FALSE]
    codes <- matrix(match(plab, unique(as.vector(plab))), nrow = nrow(plab))
    # 1 - co-association, straight into dist form (no full matrix).
    dd <- structure(
      consensus_dist_cpp(codes),
      Size = length(patterns),
      Diag = FALSE,
      Upper = FALSE,
      method = "co-association",
      class = "dist"
    )
    if (all(dd < 1 - cut)) {
      return(invisible())
    }
    hc <- stats::hclust(
      dd,
      method = "average",
      members = tabulate(pat, length(patterns))
    )
    # Count merges above the cut rather than cutting by height: average-linkage
    # heights can be off by rounding.
    g <- stats::cutree(hc, k = 1 + sum(hc$height > 1 - cut + 1e-9))[pat]
    if (max(g) == 1) {
      return(invisible())
    }
    size <- table(g)
    big <- as.integer(names(size)[size >= min_size])
    # One big group plus a few small ones is no split: the small ones would stay
    # with the node.
    if (length(big) <= 1) {
      return(invisible())
    }
    big <- big[order(-size[as.character(big)])]
    for (j in seq_along(big)) {
      child <- rows[g == big[j]]
      child_path <- paste0(node, ".", j)
      path[child] <<- child_path
      split_node(child, child_path, d + 1)
    }
  }
  for (l in unique(lineage[!is.na(lineage)])) {
    split_node(which(lineage == l), as.character(l), 2)
  }

  depth <- ifelse(
    is.na(path),
    NA_integer_,
    lengths(strsplit(ifelse(is.na(path), "", path), ".", fixed = TRUE)) - 1L
  )
  obs_table <- data.frame(
    obs = ids,
    lineage = lineage,
    depth = depth,
    path = path,
    stringsAsFactors = FALSE
  )
  obs_table <- obs_table[match(shown, ids), , drop = FALSE]
  rownames(obs_table) <- NULL
  params <- list(cut = cut, min_size = min_size)
  structure(
    list(obs = obs_table, runs = length(trees), params = params),
    class = "tree_consensus"
  )
}

#' @export
print.tree_consensus <- function(x, ...) {
  o <- x$obs[!is.na(x$obs$path), ]
  cat(
    "Consensus of",
    x$runs,
    "lineage trees:",
    length(unique(o$lineage)),
    "lineages,",
    length(unique(o$path)),
    "end nodes, deepest",
    max(o$depth),
    "\n"
  )
  by_depth <- table(o$depth)
  cat(
    "Observations by depth:",
    paste(names(by_depth), by_depth, sep = ": ", collapse = ", "),
    "\n"
  )
  invisible(x)
}

#' Consensus of fits made with different seeds
#'
#' A fit is the last state of one run of a Gibbs sampler, so it carries that
#' run's noise: another `seed` can cut a small lineage differently.
#' `lineage_consensus()` combines several fits of the same data into one set of
#' lineages, by how often the fits put two observations together.
#'
#' @section How the consensus is taken:
#' The *co-association* of two observations is the share of fits that put them
#' in the same lineage. The consensus lineages come from average-linkage
#' clustering on `1 - co-association`, cut at `1 - cut`: with `cut = 0.5`, two
#' groups are one lineage when, on average over their pairs, at least half the
#' fits put their observations together. This is the usual summary of a
#' posterior similarity matrix (Medvedovic and Sivaganesan 2002; Fred and Jain
#' 2005).
#'
#' Observations that every fit keeps together are clustered as one item
#' weighted by their number, which gives the same average linkage with far less
#' memory. Ties are broken in a fixed order (observations and fits sorted), so
#' the consensus does not depend on the order the fits or their observations
#' come in.
#'
#' A consensus is a set of lineages, not a state of the sampler: to add data,
#' continue each fit with [lineage_update()] and take the consensus again.
#'
#' @param fits A list of two or more `lineage_fit`s of the same observations
#'   (for example `lineage_seeds(...)$fits`), or the result of
#'   [lineage_seeds()] itself.
#' @param cut Share of fits (averaged over pairs, by average linkage) that must
#'   put two groups together for the consensus to keep them together.
#'
#' @return A `lineage_consensus`: a list with `obs` (a data frame with `obs`,
#'   `slice` and `lineage`, in the first fit's order; lineages are numbered
#'   from 1 in the order they first appear), `agreement` (the adjusted Rand
#'   index of each fit with the consensus), `runs` (the number of fits) and
#'   `params`.
#' @seealso [lineage_seeds()] to make the fits; [tree_consensus()] for trees.
#' @references
#' Medvedovic, M. and Sivaganesan, S. (2002). Bayesian infinite mixture model
#' based clustering of gene expression profiles. *Bioinformatics* 18,
#' 1194-1206.
#'
#' Fred, A. L. N. and Jain, A. K. (2005). Combining multiple clusterings using
#' evidence accumulation. *IEEE Transactions on Pattern Analysis and Machine
#' Intelligence* 27, 835-850.
#' @examples
#' sim <- simulate_lineages(weeks = 6, obs_per_week = 20)
#' runs <- lineage_seeds(sim$data, sim$info$date, sim$info$label, seeds = 1:3)
#' cons <- lineage_consensus(runs)
#' cons
#' adjusted_rand(cons$obs$lineage, sim$info$lineage)
#' @export
lineage_consensus <- function(fits, cut = 0.5) {
  if (is.list(fits) && !is.null(fits$fits) && !inherits(fits, "lineage_fit")) {
    fits <- fits$fits
  }
  check_consensus_fits(fits)
  if (!(is.numeric(cut) && length(cut) == 1 && cut > 0 && cut < 1)) {
    stop("`cut` must be a number between 0 and 1", call. = FALSE)
  }

  # Work in a fixed order of observations (sorted ids) and of fits (by their
  # own labels), so that the order they come in can't break a tie.
  shown <- as.character(fits[[1]]$obs$obs)
  ids <- sort(shown, method = "radix")
  lab <- vapply(
    fits,
    function(f) as.character(f$obs$lineage[match(ids, f$obs$obs)]),
    character(length(ids))
  )
  if (length(ids) == 1) {
    lab <- matrix(lab, nrow = 1)
  }
  lab <- lab[,
    order(apply(lab, 2, paste, collapse = "\r"), method = "radix"),
    drop = FALSE
  ]

  group <- consensus_groups(lab, cut)

  # Number the lineages in the order they first appear in the first fit.
  group <- group[match(shown, ids)]
  lineage <- match(group, unique(group))
  obs_table <- data.frame(
    obs = fits[[1]]$obs$obs,
    slice = fits[[1]]$obs$slice,
    lineage = lineage,
    stringsAsFactors = FALSE
  )
  agreement <- vapply(
    fits,
    function(f) {
      adjusted_rand(lineage, f$obs$lineage[match(shown, f$obs$obs)])
    },
    0
  )
  structure(
    list(
      obs = obs_table,
      agreement = agreement,
      runs = length(fits),
      params = list(cut = cut)
    ),
    class = "lineage_consensus"
  )
}

# The fits of lineage_consensus(): two or more, of the same observations.
check_consensus_fits <- function(fits) {
  if (
    !(is.list(fits) &&
      length(fits) >= 2 &&
      all(vapply(fits, inherits, TRUE, "lineage_fit")))
  ) {
    stop(
      "`fits` must be a list of two or more lineage_fit objects",
      call. = FALSE
    )
  }
  ids <- as.character(fits[[1]]$obs$obs)
  for (f in fits[-1]) {
    if (
      length(f$obs$obs) != length(ids) ||
        anyNA(match(ids, as.character(f$obs$obs)))
    ) {
      stop("all `fits` must be of the same observations", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Average-linkage groups of the rows of `lab` (observations x fits, each
# column a fit's lineage labels) at co-association `cut`. Rows with the same
# labels in every fit (the same pattern) have the same co-association with
# everyone, so the clustering is done on the distinct patterns, each weighted
# by its number of rows (hclust's `members`): the same merges above height 0,
# with memory patterns^2 rather than observations^2.
consensus_groups <- function(lab, cut) {
  key <- do.call(
    paste,
    c(lapply(seq_len(ncol(lab)), function(r) lab[, r]), sep = "\r")
  )
  patterns <- sort(unique(key), method = "radix")
  pat <- match(key, patterns)
  if (length(patterns) == 1) {
    return(rep(1L, nrow(lab)))
  }
  if (length(patterns) > 30000) {
    stop(
      "the fits disagree on too many observations for a consensus (",
      length(patterns),
      " distinct patterns of lineages)",
      call. = FALSE
    )
  }
  plab <- lab[match(patterns, key), , drop = FALSE]
  codes <- matrix(match(plab, unique(as.vector(plab))), nrow = nrow(plab))
  # 1 - co-association, straight into dist form (no full matrix).
  dd <- structure(
    consensus_dist_cpp(codes),
    Size = length(patterns),
    Diag = FALSE,
    Upper = FALSE,
    method = "co-association",
    class = "dist"
  )
  hc <- stats::hclust(
    dd,
    method = "average",
    members = tabulate(pat, length(patterns))
  )
  # Count merges above the cut rather than cutting by height: average-linkage
  # heights can be off by rounding.
  stats::cutree(hc, k = 1 + sum(hc$height > 1 - cut + 1e-9))[pat]
}

#' @export
print.lineage_consensus <- function(x, ...) {
  sizes <- table(x$obs$lineage)
  cat(
    "Consensus of",
    x$runs,
    "fits:",
    nrow(x$obs),
    "observations,",
    length(sizes),
    "lineages\n"
  )
  cat(
    "Agreement of the fits with the consensus (adjusted Rand): median",
    format(stats::median(x$agreement), digits = 3),
    "range",
    paste(format(range(x$agreement), digits = 3), collapse = " to "),
    "\n"
  )
  invisible(x)
}
