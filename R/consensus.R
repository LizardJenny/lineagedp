#' Consensus of lineage trees grown with different seeds
#'
#' One [lineage_tree()] run is noisy below the lineage: a different `seed` can split a lineage differently,
#' even though the lineage level (which comes from the fit) never moves. `tree_consensus()` combines many runs
#' on the same fit into one tree.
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
#' With `gate = TRUE`, each child must also pass the stop rule of [lineage_tree()] against the rest of its node:
#' at least `signature` items held by at least `hi` of the child and at most `lo` of the node's other
#' observations. Only items that count in full (item weight and part weight both 1) are eligible. A child
#' that fails stays with the node. This needs `data`.
#'
#' @param trees A list of two or more `lineage_tree`s from [lineage_tree()], grown on the same fit (for
#'   example with `seed = 1:20`).
#' @param data The data the trees were grown from, as for [lineage_tree()]. Needed only for `gate = TRUE`.
#' @param cut Share of runs (averaged over pairs, by average linkage) that must put two groups together for the
#'   consensus to keep them together.
#' @param min_size Smallest consensus child. By default, the trees' own `min_size`.
#' @param gate Apply the stop rule to each consensus child (see above). The default is `TRUE` when `data` is given.
#' @param signature,hi,lo The stop rule, as for [lineage_tree()]. By default, the trees' own.
#' @param item_weights,part_weights As for [lineage_tree()]. By default, the trees' own.
#'
#' @return A `tree_consensus`: a list with `obs` (a data frame with `obs`, `lineage`, `depth` and `path`,
#'   laid out like a tree's `obs`), `runs` (the number of trees) and `params`. [tree_cut()] cuts it at any depth.
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' trees <- lapply(1:3, function(s) lineage_tree(fit, sim$data, sim$item_weights, sim$part_weights,
#'                                               max_depth = 2, seed = s))
#' cons <- tree_consensus(trees, sim$data)
#' head(tree_cut(cons, 1))
#' @export
tree_consensus <- function(trees,
                           data = NULL,
                           cut = 0.5,
                           min_size = NULL,
                           gate = !is.null(data),
                           signature = NULL,
                           hi = NULL,
                           lo = NULL,
                           item_weights = NULL,
                           part_weights = NULL) {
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
  if (is.null(signature)) signature <- p1$signature
  if (is.null(hi)) hi <- p1$hi
  if (is.null(lo)) lo <- p1$lo
  if (is.null(item_weights)) item_weights <- p1$item_weights
  if (is.null(part_weights)) part_weights <- p1$part_weights
  if (!(is.numeric(cut) && length(cut) == 1 && cut > 0 && cut < 1)) stop("`cut` must be a number between 0 and 1", call. = FALSE)
  if (!(is.numeric(min_size) && length(min_size) == 1 && min_size >= 1)) stop("`min_size` must be one number, 1 or more", call. = FALSE)
  if (!(is.logical(gate) && length(gate) == 1 && !is.na(gate))) stop("`gate` must be TRUE or FALSE", call. = FALSE)
  if (gate && is.null(data)) stop("`gate = TRUE` needs `data`", call. = FALSE)

  # One column of paths per run, rows in the order of the first tree.
  paths <- vapply(trees, function(tr) as.character(tr$obs$path[match(ids, tr$obs$obs)]), character(length(ids)))
  if (length(ids) == 1) paths <- matrix(paths, nrow = 1)
  parts <- strsplit(ifelse(is.na(paths), "", paths), ".", fixed = TRUE)
  dim(parts) <- dim(paths)
  max_level <- max(lengths(parts))
  at_depth <- function(rows, d) {  # d counts levels, 1 = lineage
    out <- vapply(parts[rows, , drop = FALSE], function(p) paste(p[seq_len(min(d, length(p)))], collapse = "."), "")
    matrix(out, nrow = length(rows))
  }

  held <- NULL
  if (gate) {
    stopifnot(is.data.frame(data), all(c("obs", "item", "count") %in% names(data)))
    part <- row_parts(data)
    item <- as.character(data$item)
    full <- lookup_weight(part, part_weights) == 1 & lookup_weight(item, item_weights) == 1 &
      as.numeric(data$count) > 0 & as.character(data$obs) %in% as.character(ids)
    item_names <- sort(unique(item[full]))
    held <- matrix(FALSE, length(ids), length(item_names))
    held[cbind(match(as.character(data$obs[full]), as.character(ids)), match(item[full], item_names))] <- TRUE
  }
  passes <- function(child, rest) {
    a <- colMeans(held[child, , drop = FALSE])
    b <- colMeans(held[rest, , drop = FALSE])
    sum(a >= hi & b <= lo) >= signature
  }

  path <- ifelse(is.na(lineage), NA_character_, as.character(lineage))
  split_node <- function(rows, node, d) {
    if (length(rows) < 2 * min_size || d > max_level) return(invisible())
    lab <- at_depth(rows, d)
    co <- matrix(0, length(rows), length(rows))
    for (r in seq_len(ncol(lab))) co <- co + outer(lab[, r], lab[, r], "==")
    co <- co / ncol(lab)
    if (all(co > cut)) return(invisible())
    hc <- stats::hclust(stats::as.dist(1 - co), method = "average")
    # Count merges above the cut rather than cutting by height: average-linkage heights can be off by rounding.
    g <- stats::cutree(hc, k = 1 + sum(hc$height > 1 - cut + 1e-9))
    if (max(g) == 1) return(invisible())
    size <- table(g)
    big <- as.integer(names(size)[size >= min_size])
    if (gate && length(big) > 0) {
      big <- big[vapply(big, function(k) passes(rows[g == k], rows[g != k]), TRUE)]
    }
    # Without the gate, one big group plus a few small ones is no split: the small ones would stay with the node.
    if (length(big) == 0 || (length(big) == 1 && (!gate || all(g == big)))) return(invisible())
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
  params <- list(cut = cut, min_size = min_size, gate = gate, signature = signature, hi = hi, lo = lo,
                 item_weights = item_weights, part_weights = part_weights)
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
