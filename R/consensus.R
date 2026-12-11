#' Consensus of lineage trees grown with different seeds
#'
#' One [lineage_tree()] run is noisy below the lineage: a different `seed` can split a lineage differently,
#' even though the lineage level (which comes from the fit) never moves. `tree_consensus()` combines many runs
#' on the same fit into one tree.
#'
#' @section Lists between branches:
#' With `hybrid = TRUE` (the default for trees grown with `hybrid` set), an observation that ends at a
#' node's depth or above in at least `cut` of the runs stays with the consensus node and takes no part in
#' clustering it.
#'
#' @section How the consensus is cut:
#' Inside each lineage, the tree is cut from the top down. At depth `d`, two observations are counted together
#' in a run when they share their depth-`d` node there. An observation that ends in an inner node shares that
#' node with the node's other remaining observations. The *co-association* of two observations is the share
#' of runs that count them together. Each consensus node is split by average-linkage clustering on
#' `1 - co-association`, cut at `1 - cut`, so with `cut = 0.5` two groups stay together when, on average, at
#' least half the runs put their observations together. Groups under `min_size` stay with the node. A node with a single group left is not
#' split. Each group is then split again, one level deeper, until no node splits or the runs' deepest level is
#' reached. Children are numbered biggest first.
#'
#' Observations with the same node in every run are clustered as one item weighted by their number, which
#' gives the same average linkage with far less memory. Ties are broken in a fixed order (observations and
#' runs sorted), so the consensus does not depend on the order the trees or their observations come in.
#'
#' @param trees A list of two or more `lineage_tree`s from [lineage_tree()], grown on the same fit (for
#'   example with `seed = 1:20`).
#' @param cut Share of runs (averaged over pairs, by average linkage) that must put two groups together for the
#'   consensus to keep them together.
#' @param min_size Smallest consensus child. By default, the trees' own `min_size`.
#' @param hybrid Keep observations that most runs leave at a node with that node. With trees grown with
#'   [lineage_tree()]'s `hybrid` option, an observation that ends in an inner node is one that does not
#'   clearly belong to any child, so it should not form a consensus child of its own. With `hybrid = TRUE`,
#'   an observation stays with a consensus node when, in at least `cut` of the runs, it ends at that node's
#'   depth or above; only the others are clustered. By default `TRUE` when every tree was grown with
#'   `hybrid` set, otherwise `FALSE` (observations ending in an inner node are clustered like the rest).
#'
#' @return A `tree_consensus`: a list with `obs` (a data frame with `obs`, `lineage`, `depth` and `path`,
#'   laid out like a tree's `obs`), `runs` (the number of trees) and `params`. [tree_cut()] cuts it at any depth.
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' trees <- lapply(1:3, function(s) lineage_tree(fit, sim$data, sim$item_weights, sim$part_weights,
#'                                               max_depth = 2, seed = s))
#' cons <- tree_consensus(trees)
#' head(tree_cut(cons, 1))
#' @export
tree_consensus <- function(trees,
                           cut = 0.5,
                           min_size = NULL,
                           hybrid = NULL) {
  if (!(is.list(trees) && length(trees) >= 2 && all(vapply(trees, inherits, TRUE, "lineage_tree")))) {
    stop("`trees` must be a list of two or more lineage_tree objects", call. = FALSE)
  }
  ids <- trees[[1]]$obs$obs
  lineage <- trees[[1]]$obs$lineage
  for (tr in trees[-1]) {
    o <- tr$obs[match(ids, tr$obs$obs), ]
    if (length(tr$obs$obs) != length(ids) || anyNA(o$obs) || !identical(is.na(o$lineage), is.na(lineage)) ||
        any(o$lineage != lineage, na.rm = TRUE)) {
      stop("all `trees` must be grown on the same fit (same observations and lineages)", call. = FALSE)
    }
  }
  p1 <- trees[[1]]$params
  if (is.null(min_size)) min_size <- p1$min_size
  if (is.null(hybrid)) hybrid <- all(vapply(trees, function(tr) !is.null(tr$params$hybrid), TRUE))
  if (!(is.logical(hybrid) && length(hybrid) == 1 && !is.na(hybrid))) stop("`hybrid` must be TRUE or FALSE", call. = FALSE)
  if (!(is.numeric(cut) && length(cut) == 1 && cut > 0 && cut < 1)) stop("`cut` must be a number between 0 and 1", call. = FALSE)
  if (!(is.numeric(min_size) && length(min_size) == 1 && min_size >= 1)) stop("`min_size` must be one number, 1 or more", call. = FALSE)

  # Work in a fixed order of observations (sorted ids), so that the order they come in can't break a tie;
  # the result is put back in the first tree's order at the end.
  shown <- ids
  ids <- sort(ids, method = "radix")
  lineage <- lineage[match(ids, shown)]

  # One column of paths per run, one row per observation.
  paths <- vapply(trees, function(tr) as.character(tr$obs$path[match(ids, tr$obs$obs)]), character(length(ids)))
  if (length(ids) == 1) paths <- matrix(paths, nrow = 1)
  parts <- strsplit(ifelse(is.na(paths), "", paths), ".", fixed = TRUE)
  dim(parts) <- dim(paths)
  max_level <- max(lengths(parts))
  at_depth <- function(rows, d) {  # d counts levels, 1 = lineage
    out <- vapply(parts[rows, , drop = FALSE], function(p) paste(p[seq_len(min(d, length(p)))], collapse = "."), "")
    matrix(out, nrow = length(rows))
  }

  path <- ifelse(is.na(lineage), NA_character_, as.character(lineage))
  split_node <- function(rows, node, d) {
    if (hybrid && length(rows) > 0) {
      # Observations that end at this node or above in at least `cut` of the runs stay with it.
      ends_here <- matrix(lengths(parts[rows, , drop = FALSE]) < d, nrow = length(rows))
      rows <- rows[rowMeans(ends_here) < cut]
    }
    if (length(rows) < 2 * min_size || d > max_level) return(invisible())
    lab <- at_depth(rows, d)
    # Observations with the same node in every run (the same pattern) have the same co-association with
    # everyone, so the co-association is taken between distinct patterns. Patterns are sorted, so ties in
    # the clustering (common with few runs, as co-associations are multiples of 1 / runs) are broken the same
    # way whatever order the observations come in. Average linkage on the patterns, each weighted by its number of observations (hclust's
    # `members`), merges as average linkage on the observations does once each pattern's identical copies
    # have merged at height 0. The cut is the same, and the memory is patterns^2 rather than observations^2.
    # Runs are put in a fixed order (by their own labels) first, so the order the trees are given in
    # doesn't change the sort either.
    lab <- lab[, order(apply(lab, 2, paste, collapse = "\r"), method = "radix"), drop = FALSE]
    key <- do.call(paste, c(lapply(seq_len(ncol(lab)), function(r) lab[, r]), sep = "\r"))
    patterns <- sort(unique(key), method = "radix")
    pat <- match(key, patterns)
    if (length(patterns) == 1) return(invisible())
    plab <- lab[match(patterns, key), , drop = FALSE]
    codes <- matrix(match(plab, unique(as.vector(plab))), nrow = nrow(plab))
    # 1 - co-association, straight into dist form (no full matrix).
    dd <- structure(consensus_dist_cpp(codes), Size = length(patterns), Diag = FALSE, Upper = FALSE,
                    method = "co-association", class = "dist")
    if (all(dd < 1 - cut)) return(invisible())
    hc <- stats::hclust(dd, method = "average", members = tabulate(pat, length(patterns)))
    # Count merges above the cut rather than cutting by height: average-linkage heights can be off by rounding.
    g <- stats::cutree(hc, k = 1 + sum(hc$height > 1 - cut + 1e-9))[pat]
    if (max(g) == 1) return(invisible())
    size <- table(g)
    big <- as.integer(names(size)[size >= min_size])
    # One big group plus a few small ones is no split: the small ones would stay with the node.
    if (length(big) <= 1) return(invisible())
    big <- big[order(-size[as.character(big)])]
    for (j in seq_along(big)) {
      child <- rows[g == big[j]]
      child_path <- paste0(node, ".", j)
      path[child] <<- child_path
      split_node(child, child_path, d + 1)
    }
  }
  for (l in unique(lineage[!is.na(lineage)])) split_node(which(lineage == l), as.character(l), 2)

  depth <- ifelse(is.na(path), NA_integer_, lengths(strsplit(ifelse(is.na(path), "", path), ".", fixed = TRUE)) - 1L)
  obs_table <- data.frame(obs = ids, lineage = lineage, depth = depth, path = path, stringsAsFactors = FALSE)
  obs_table <- obs_table[match(shown, ids), , drop = FALSE]
  rownames(obs_table) <- NULL
  params <- list(cut = cut, min_size = min_size, hybrid = hybrid)
  structure(list(obs = obs_table, runs = length(trees), params = params), class = "tree_consensus")
}

#' @export
print.tree_consensus <- function(x, ...) {
  o <- x$obs[!is.na(x$obs$path), ]
  cat("Consensus of", x$runs, "lineage trees:", length(unique(o$lineage)), "lineages,",
      length(unique(o$path)), "end nodes, deepest", max(o$depth), "\n")
  by_depth <- table(o$depth)
  cat("Observations by depth:", paste(names(by_depth), by_depth, sep = ": ", collapse = ", "), "\n")
  invisible(x)
}
