#' Grow a tree of variants inside each lineage
#'
#' [lineage_variants()] splits each lineage once, into variants. Many real groupings are deeper than that:
#' SARS-CoV-2 Pango lineages, MeSH headings and patent classes are nested trees of unknown depth.
#' `lineage_tree()` runs the same temporal split inside each lineage, then inside each branch it finds, and
#' so on down, keeping a branch only while the evidence supports it, so the data decide how deep each
#' branch goes.
#'
#' @section How a node is split:
#' A node is fitted with the temporal method of [lineage_variants()], one level down: its observations are
#' the node's own, and a new branch's prior is centred on the node's own item mix of the slice before (at
#' strength `base`), so only the items that set a branch apart count as evidence for it. Branches that pass
#' the stop rule become the node's *offshoots*, one level deeper; everything else stays with the node
#' itself. What stays is then split again, round after round, so a node can shed several offshoots, until a
#' round finds none (or after `max_rounds`). Each offshoot is then grown the same way. This matches how
#' Pango names SARS-CoV-2: genomes of B.1 itself keep the name B.1 while its sublineages B.1.1, B.1.2, ...
#' branch off it, so an observation can end in an inner node. A node stops when what stays with it has
#' fewer than `min_n` observations, when the sampler finds a single branch, when no branch passes the stop
#' rule, or at `max_depth`.
#'
#' @section Letting the data choose the depth:
#' The stop rule decides each split on the node's own observations, so on data whose real structure is shallow
#' (a lineage and its builds) it can keep finding small, unstable splits several levels down. With
#' `prune = TRUE` the tree is grown as above on all but a random share `prune_share` of the observations, and
#' then pruned on that share, from the bottom up. Each offshoot is weighed against folding it, with everything
#' below it, back into its parent: the observations set aside that reach the parent are walked down the tree
#' both ways, as held-out observations are placed (see `heldout` below), and the offshoot stays only if it
#' raises the sum of their scores by more than `depth_penalty` times its depth, for each of them that ends in
#' it (counting at least one). With `depth_penalty = 0` an offshoot stays if it predicts the observations set
#' aside better at all; a positive penalty asks more of deeper offshoots. The observations set aside are then
#' placed in the pruned tree and kept as members. A node that lost all its offshoots has status `"pruned"`.
#' `max_depth` is a hard cap on top of this; [lineage_tune()] can choose both (see [tune_space()]).
#'
#' @section The stop rule:
#' With `gate = TRUE` (the default) a branch becomes an offshoot only if it has at least `signature`
#' *signature items* against the rest of its node: items held by at least `hi` of the offshoot's
#' observations and at most `lo` of the node's other observations. Only items that count in full (item
#' weight and part weight both 1) are eligible, as in [promote_variants()]. The rule is one-sided: what
#' stays with the node need not hold anything its offshoots lack, as a SARS-CoV-2 parent lineage carries
#' no mutation its sublineages have lost.
#'
#' The sampler's branches are seldom pure: it tends to put part of a distinct branch in its own cluster and
#' leave the rest elsewhere, and to cut a branch with nothing of its own into eras. So with
#' `regroup = TRUE` (the default) each branch only nominates *candidate* items, held by at least
#' `(hi + lo) / 2` of it and enriched in it by at least `(hi - lo) / 2` over the rest of the node. The
#' offshoot is then every observation of the node holding at least `regroup_share` of those items, and the
#' stop rule is applied to that regrouped offshoot. An observation claimed by two offshoots goes to the one
#' whose signature items it holds the larger share of. This is how Pango assigns a genome to a sublineage,
#' by its defining mutations. With `regroup = FALSE` the rule is applied to the sampler's branches as they
#' are. With `gate = FALSE` every branch but the biggest becomes an offshoot, which over-splits dense data.
#'
#' @inheritParams lineage_variants
#' @param max_depth Deepest level to split to: depth 0 is the lineage, depth 1 its first split (the
#'   variants of [lineage_variants()]), and so on.
#' @param gate Apply the stop rule (see the section above).
#' @param signature,hi,lo The stop rule: signature items a branch needs, and the shares that make an item a
#'   signature item.
#' @param regroup Rebuild each candidate offshoot from its signature items before applying the stop rule
#'   (see the section above). Only used with `gate = TRUE`.
#' @param regroup_share Share of an offshoot's candidate items an observation must hold to join it.
#' @param max_rounds Most rounds of splitting per node (see the section on how a node is split).
#' @param holdout Optional logical vector, laid out like `date`: observations to leave out of growing the
#'   tree. Each is then placed in the tree and scored (`heldout` in the value), which is how
#'   [lineage_tune()] compares trees without ground truth. They keep the lineage `fit` gives them.
#' @param prune Grow the tree on all but `prune_share` of the observations, then prune it on those (see the
#'   section on letting the data choose the depth).
#' @param prune_share Share of the observations (not held out) set aside to prune on, drawn with `seed`.
#' @param depth_penalty What an offshoot at depth `d` must add to the held-out score (summed log predictive
#'   probability per weighted copy) for each observation set aside that ends in it, times `d`.
#'
#' @return An object of class `lineage_tree`, a list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `lineage`, `node` (the deepest node that holds it, which
#'     can be an inner node), `depth` (that node's depth) and `path` (its path, such as `"12.2.1"`: lineage
#'     12, its second offshoot, and that offshoot's first) and `held_out`. `NA` where the lineage is `NA`.
#'     Held-out observations are placed as described under `heldout`.}
#'   \item{`nodes`}{One row per node: `node`, `parent` (`NA` for a lineage), `lineage`, `depth`, `path`,
#'     `n` (observations in the node and below it), `children` (offshoots), `status` (why the node stopped
#'     shedding offshoots: `"small"`, `"no_split"`, `"gate"`, `"max_rounds"`, `"max_depth"` or, with `prune`,
#'     `"pruned"`), `own`
#'     (observations that end in the node itself) and a list column `signature`: the node's signature items
#'     against the rest of its parent (`item`, `share`, `share_other`; empty for lineages and with
#'     `gate = FALSE`).}
#'   \item{`heldout`}{With `holdout`, one row per held-out observation: `obs`, `node` (where it was placed)
#'     and `score`. An observation starts at its lineage and moves down to the child whose item mix (the
#'     child and all below it) predicts it best, while that beats the mix of the observations that stay
#'     with the node itself; `score` is its mean log predictive probability per weighted copy under the
#'     mix of the node it stops at, smoothed by `beta`. `NULL` without `holdout`.}
#'   \item{`prune`}{With `prune = TRUE`, a list: `obs`, the observations set aside, and `splits`, one row per
#'     offshoot of the grown tree, deepest first: `path` (in the grown tree), `depth`, `n`, `held` (observations
#'     set aside that ended in it), `gain` (what it added to their summed score), `kept` and `path_after` (its
#'     path in the pruned tree). `NULL` otherwise.}
#'   \item{`params`}{The settings.}
#' }
#'
#' @seealso [tree_cut()] for the groups at one depth.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 40, seed = 3)
#' fit <- lineage_fit(sim$data, sim$info$date, sim$info$label,
#'                    item_weights = sim$item_weights, part_weights = sim$part_weights)
#' tree <- lineage_tree(fit, sim$data, sim$item_weights, sim$part_weights)
#' tree
#' head(tree_cut(tree, 1))
#' @export
lineage_tree <- function(fit,
                         data,
                         item_weights = NULL,
                         part_weights = NULL,
                         date = NULL,
                         max_depth = 8,
                         min_n = 40,
                         gate = TRUE,
                         signature = 1,
                         hi = 0.9,
                         lo = 0.1,
                         regroup = TRUE,
                         regroup_share = 0.5,
                         max_rounds = 10,
                         alpha = 0.5,
                         carry = 500,
                         evidence = 0.35,
                         base = 50,
                         split_merge = 5,
                         split_near = 0.9,
                         split_scans = 2,
                         stop_after = 3,
                         slice_days = 7,
                         half_life = 7,
                         beta = 0.03,
                         min_mass = 0.05,
                         sweeps = 30,
                         min_size = 5,
                         seed = 1,
                         cores = 1,
                         holdout = NULL,
                         prune = FALSE,
                         prune_share = 0.2,
                         depth_penalty = 0) {
  lin <- lineage_table(fit)
  stopifnot(is.data.frame(data), all(c("obs", "item", "count") %in% names(data)))
  for (arg in c("alpha", "carry", "evidence", "slice_days", "half_life", "beta", "min_mass")) {
    value <- get(arg)
    if (!(is.numeric(value) && length(value) == 1 && is.finite(value) && value > 0)) {
      stop("`", arg, "` must be one positive number", call. = FALSE)
    }
  }
  for (arg in c("base", "split_merge", "split_scans", "stop_after", "max_depth", "signature")) {
    value <- get(arg)
    if (!(is.numeric(value) && length(value) == 1 && is.finite(value) && value >= 0)) {
      stop("`", arg, "` must be one number, 0 or more", call. = FALSE)
    }
  }
  for (arg in c("hi", "lo", "split_near")) {
    value <- get(arg)
    if (!(is.numeric(value) && length(value) == 1 && value >= 0 && value <= 1)) {
      stop("`", arg, "` must be a number from 0 to 1", call. = FALSE)
    }
  }
  if (!(is.logical(gate) && length(gate) == 1 && !is.na(gate))) stop("`gate` must be TRUE or FALSE", call. = FALSE)
  if (!(is.logical(prune) && length(prune) == 1 && !is.na(prune))) stop("`prune` must be TRUE or FALSE", call. = FALSE)
  if (!(is.numeric(prune_share) && length(prune_share) == 1 && is.finite(prune_share) && prune_share > 0 &&
        prune_share < 1)) {
    stop("`prune_share` must be a number between 0 and 1", call. = FALSE)
  }
  if (!(is.numeric(depth_penalty) && length(depth_penalty) == 1 && is.finite(depth_penalty) && depth_penalty >= 0)) {
    stop("`depth_penalty` must be one number, 0 or more", call. = FALSE)
  }
  if (!(is.numeric(cores) && length(cores) == 1 && is.finite(cores) && cores >= 1 && cores == floor(cores))) {
    stop("`cores` must be a whole number, 1 or more", call. = FALSE)
  }
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  ids <- unique(as.character(data$obs))
  lineage <- lin$lineage[match(ids, lin$obs)]
  days <- variant_days(fit, date, ids)
  is_held <- if (is.null(holdout)) rep(FALSE, length(ids)) else as.logical(per_obs(holdout, ids, "holdout"))
  if (anyNA(is_held)) stop("`holdout` must be TRUE or FALSE for every observation", call. = FALSE)
  # With `prune`, a random share of the other observations is set aside to prune the grown tree.
  is_prune <- rep(FALSE, length(ids))
  if (prune) {
    cand <- which(!is_held & !is.na(lineage))
    is_prune[cand] <- with_seed(seed, stats::runif(length(cand))) < prune_share
  }
  # Held-out (and pruning) observations keep their lineage but take no part in growing the tree.
  fitted_lineage <- lineage
  fitted_lineage[is_held | is_prune] <- NA

  x <- row_weights(data, item_weights, part_weights) * evidence
  token <- paste(row_parts(data), as.character(data$item), sep = "\r")
  row_obs <- match(as.character(data$obs), ids)
  obs_rows <- rows_by_obs(row_obs, length(ids))

  # Items each observation holds in full, once each, as integer codes (for the stop rule).
  part <- row_parts(data)
  item <- as.character(data$item)
  full <- lookup_weight(part, part_weights) == 1 & lookup_weight(item, item_weights) == 1 &
    as.numeric(data$count) > 0
  item_names <- sort(unique(item[full]))
  held <- split(match(item[full], item_names), factor(row_obs[full], levels = seq_along(ids)))
  held <- lapply(held, unique)

  each <- if (cores > 1 && .Platform$OS.type == "unix") {
    function(x, f) parallel::mclapply(x, f, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply
  }
  split_node <- function(members) {
    temporal_variants(members, obs_rows, token, x, days, alpha = alpha, carry = carry, base = base,
                      split_merge = split_merge, split_near = split_near, split_scans = split_scans,
                      stop_after = stop_after, slice_days = slice_days, half_life = half_life, beta = beta,
                      min_mass = min_mass, sweeps = sweeps, min_size = min_size, seed = seed)
  }
  # Share of observations holding each item, as a full-length vector over item_names.
  shares <- function(members) {
    tabulate(unlist(held[members], use.names = FALSE), nbins = length(item_names)) / length(members)
  }
  own <- function(a, b) {
    keep <- which(a >= hi & b <= lo)
    out <- data.frame(item = item_names[keep], share = a[keep], share_other = b[keep],
                      stringsAsFactors = FALSE)
    out[order(-out$share, out$item, method = "radix"), , drop = FALSE]
  }
  no_items <- data.frame(item = character(), share = numeric(), share_other = numeric(),
                         stringsAsFactors = FALSE)

  # The stop rule on one node's branches (biggest first). Returns the offshoots and their signature items,
  # and what is left of the node (`own`), or NULL when no branch passes.
  apply_gate <- function(branches) {
    all_members <- unlist(branches, use.names = FALSE)
    if (!gate) {
      return(list(offshoots = branches[-1], signature = rep(list(no_items), length(branches) - 1),
                  own = branches[[1]]))
    }
    total <- shares(all_members) * length(all_members)
    rest_of <- function(members, own_share) {
      (total - own_share * length(members)) / (length(all_members) - length(members))
    }
    held_by <- function(codes) vapply(held[all_members], function(h) mean(codes %in% h), 0)

    offshoots <- list()
    sigs <- list()
    seen <- character()
    for (b in seq_along(branches)) {
      members <- branches[[b]]
      if (length(members) == length(all_members)) next
      own_share <- shares(members)
      if (regroup) {
        # Candidate items: held by at least (hi + lo) / 2 of the branch and enriched in it by at least
        # (hi - lo) / 2 over the rest of the node (looser than the rule itself, as branches are seldom pure). The offshoot is then every observation of the node holding at least
        # `regroup_share` of them.
        rest <- rest_of(members, own_share)
        codes <- which(own_share >= (hi + lo) / 2 & own_share - rest >= (hi - lo) / 2)
        if (length(codes) < signature) next
        key <- paste(codes, collapse = " ")
        if (key %in% seen) next
        seen <- c(seen, key)
        members <- all_members[held_by(codes) >= regroup_share]
        if (length(members) < min_size || length(members) == length(all_members)) next
        own_share <- shares(members)
      }
      sig <- own(own_share, rest_of(members, own_share))
      if (nrow(sig) < signature) next
      offshoots[[length(offshoots) + 1]] <- members
      sigs[[length(sigs) + 1]] <- sig
    }
    if (length(offshoots) == 0) return(NULL)

    # An observation claimed by more than one offshoot goes to the one whose signature items it holds the
    # largest share of (ties: the bigger offshoot). Observations claimed by none stay with the node. Without
    # regrouping, branches are disjoint and the biggest passing branch keeps the node's own place only if
    # every branch passed.
    if (length(offshoots) > 1) {
      ord <- order(-lengths(offshoots))
      offshoots <- offshoots[ord]
      sigs <- sigs[ord]
      score <- vapply(sigs, function(sg) held_by(match(sg$item, item_names)), numeric(length(all_members)))
      score <- matrix(score, nrow = length(all_members))
      claimed <- vapply(offshoots, function(o) all_members %in% o, logical(length(all_members)))
      claimed <- matrix(claimed, nrow = length(all_members))
      score[!claimed] <- -1
      best <- max.col(score, ties.method = "first")
      to <- ifelse(rowSums(claimed) > 0, best, 0L)
      offshoots <- lapply(seq_along(offshoots), function(k) all_members[to == k])
      keep <- lengths(offshoots) >= min_size
      offshoots <- offshoots[keep]
      sigs <- sigs[keep]
      if (length(offshoots) == 0) return(NULL)
    }
    taken <- unlist(offshoots, use.names = FALSE)
    own_members <- setdiff(all_members, taken)
    if (length(own_members) == 0) {
      # Every branch passed: the biggest stays as the node's own.
      own_members <- offshoots[[1]]
      offshoots <- offshoots[-1]
      sigs <- sigs[-1]
      if (length(offshoots) == 0) return(NULL)
    }
    list(offshoots = lapply(offshoots, sort), signature = sigs, own = sort(own_members))
  }

  # Nodes, grown breadth first. Lineages are depth 0, biggest first, ties by id.
  sizes <- table(fitted_lineage)
  if (prune) {
    # A lineage whose growing observations were all set aside for pruning still gets a node.
    extra <- setdiff(unique(lineage[is_prune]), c(names(sizes), NA))
    sizes <- c(sizes, stats::setNames(rep(0L, length(extra)), extra))
  }
  roots <- as.integer(names(sizes))
  roots <- roots[order(-as.integer(sizes[as.character(roots)]), roots)]
  node_members <- lapply(roots, function(k) which(fitted_lineage == k))
  nodes <- data.frame(node = seq_along(roots), parent = NA_integer_, lineage = roots, depth = 0L,
                      path = as.character(roots), n = lengths(node_members), children = 0L,
                      status = NA_character_, stringsAsFactors = FALSE)
  node_sig <- rep(list(no_items), length(roots))

  # One node: split what is left of it again and again, each round taking off the branches that pass the
  # stop rule as offshoots, until a round finds none. What is left stays with the node itself.
  grow_node <- function(members) {
    offshoots <- list()
    sigs <- list()
    status <- "small"
    for (round in seq_len(max_rounds)) {
      if (length(members) < max(min_n, 2 * min_size)) {
        status <- "small"
        break
      }
      branches <- split_node(members)
      if (length(branches) < 2) {
        status <- "no_split"
        break
      }
      kept <- apply_gate(branches)
      if (is.null(kept)) {
        status <- "gate"
        break
      }
      offshoots <- c(offshoots, kept$offshoots)
      sigs <- c(sigs, kept$signature)
      members <- kept$own
      status <- "max_rounds"
    }
    list(offshoots = offshoots, signature = sigs, own = members, status = status)
  }

  # Nodes, grown breadth first.
  frontier <- seq_along(roots)
  while (length(frontier) > 0) {
    deep <- nodes$depth[frontier] >= max_depth
    nodes$status[frontier[deep]] <- "max_depth"
    todo <- frontier[!deep]
    found <- each(node_members[todo], grow_node)
    frontier <- integer()
    for (i in seq_along(todo)) {
      parent <- todo[i]
      got <- found[[i]]
      nodes$status[parent] <- got$status
      node_members[[parent]] <- got$own
      if (length(got$offshoots) == 0) next
      # Offshoots numbered biggest first.
      ord <- order(-lengths(got$offshoots))
      kids <- got$offshoots[ord]
      first <- nrow(nodes) + 1L
      new <- data.frame(node = first + seq_along(kids) - 1L, parent = parent,
                        lineage = nodes$lineage[parent], depth = nodes$depth[parent] + 1L,
                        path = paste(nodes$path[parent], seq_along(kids), sep = "."),
                        n = lengths(kids), children = 0L, status = NA_character_,
                        stringsAsFactors = FALSE)
      nodes <- rbind(nodes, new)
      node_members <- c(node_members, kids)
      node_sig <- c(node_sig, got$signature[ord])
      nodes$children[parent] <- length(kids)
      frontier <- c(frontier, new$node)
    }
  }

  w_rows <- row_weights(data, item_weights, part_weights)
  prune_table <- NULL
  if (prune) {
    nodes$signature <- node_sig
    pr <- tree_prune(nodes, node_members, which(is_prune), lineage, obs_rows, token, w_rows, beta, depth_penalty)
    nodes <- pr$nodes
    node_sig <- nodes$signature
    nodes$signature <- NULL
    node_members <- pr$node_members
    prune_table <- list(obs = ids[is_prune], splits = pr$splits)
  }

  # Every observation ends in the deepest node that holds it.
  home <- rep(NA_integer_, length(ids))
  for (k in seq_len(nrow(nodes))) home[node_members[[k]]] <- k
  nodes$own <- tabulate(home, nbins = nrow(nodes))
  if (prune) {
    # Sizes count the observations set aside for pruning, now placed.
    nodes$n <- nodes$own
    for (k in rev(seq_len(nrow(nodes)))) {
      p <- nodes$parent[k]
      if (!is.na(p)) nodes$n[p] <- nodes$n[p] + nodes$n[k]
    }
  }
  heldout_table <- NULL
  if (any(is_held)) {
    placed <- tree_heldout(nodes, node_members, which(is_held & !is.na(lineage)), lineage, obs_rows, token,
                           w_rows, beta)
    home[placed$index] <- placed$node
    heldout_table <- data.frame(obs = ids[placed$index], node = placed$node, score = placed$score,
                                stringsAsFactors = FALSE)
  }
  obs_table <- data.frame(obs = ids, lineage = lineage, node = home, depth = nodes$depth[home],
                          path = nodes$path[home], held_out = is_held, stringsAsFactors = FALSE)
  nodes$signature <- node_sig

  params <- list(item_weights = item_weights, part_weights = part_weights, max_depth = max_depth,
                 min_n = min_n, gate = gate, signature = signature, hi = hi, lo = lo,
                 regroup = regroup, regroup_share = regroup_share, max_rounds = max_rounds, alpha = alpha, carry = carry, evidence = evidence, base = base, split_merge = split_merge,
                 split_near = split_near, split_scans = split_scans, stop_after = stop_after,
                 slice_days = slice_days, half_life = half_life, beta = beta, min_mass = min_mass,
                 sweeps = sweeps, min_size = min_size, seed = seed, prune = prune, prune_share = prune_share,
                 depth_penalty = depth_penalty)
  structure(list(obs = obs_table, nodes = nodes, heldout = heldout_table, prune = prune_table, params = params),
            class = "lineage_tree")
}

# Prune a grown tree on observations set aside for it, from the bottom up. Each offshoot is weighed against
# folding it (and everything below it) back into its parent: the observations set aside that reach the parent
# are walked down the tree both ways (see tree_heldout()), and the offshoot stays only if it raises the sum of
# their scores by more than `depth_penalty` times its depth for each of them that ends in it (at least one).
# Returns the pruned nodes (renumbered, paths redrawn), their members, the placed observations (as members)
# and one row per offshoot weighed.
tree_prune <- function(nodes, node_members, index, lineage, obs_rows, token, w, beta, depth_penalty) {
  n_nodes <- nrow(nodes)
  n_vocab <- length(unique(token))
  vocab <- unique(token[unlist(obs_rows[index], use.names = FALSE)])
  tok <- match(token, vocab)
  counts <- tree_counts(node_members, obs_rows, tok, w, length(vocab))
  own <- counts$counts
  own_total <- counts$total
  below <- own
  below_total <- own_total
  for (k in rev(seq_len(n_nodes))) {
    p <- nodes$parent[k]
    if (!is.na(p)) {
      below[p, ] <- below[p, ] + below[k, ]
      below_total[p] <- below_total[p] + below_total[k]
    }
  }
  log_mix <- function(cnt, total) log(cnt + beta) - log(total + beta * n_vocab)
  own_log <- log_mix(own, own_total)
  below_log <- log_mix(below, below_total)
  kids <- split(seq_len(n_nodes), factor(nodes$parent, levels = seq_len(n_nodes)))
  anc <- vector("list", n_nodes)
  for (k in seq_len(n_nodes)) anc[[k]] <- c(if (!is.na(nodes$parent[k])) anc[[nodes$parent[k]]], k)
  root_of <- stats::setNames(which(is.na(nodes$parent)), nodes$lineage[is.na(nodes$parent)])

  # Each set-aside observation's score under each node's own and subtree mixes, one column per node, so a
  # walk only looks scores up; weighing an offshoot changes one column of `own_score`.
  li <- rep(seq_along(index), lengths(obs_rows[index]))
  rows_all <- unlist(obs_rows[index], use.names = FALSE)
  tw <- w[rows_all]
  tw <- tw / as.vector(rowsum(tw, li, reorder = TRUE))[li]
  tk <- tok[rows_all]
  score_col <- function(lp) as.vector(rowsum(tw * lp[tk], li, reorder = TRUE))
  own_score <- vapply(seq_len(n_nodes), function(k) score_col(own_log[k, ]), numeric(length(index)))
  below_score <- vapply(seq_len(n_nodes), function(k) score_col(below_log[k, ]), numeric(length(index)))
  own_score <- matrix(own_score, nrow = length(index))
  below_score <- matrix(below_score, nrow = length(index))
  walk <- function(i, k) {
    repeat {
      here <- own_score[i, k]
      ch <- kids[[k]]
      if (length(ch) == 0) break
      there <- below_score[i, ch]
      if (max(there) <= here) break
      k <- ch[which.max(there)]
    }
    c(k, here)
  }
  at <- rep(NA_integer_, length(index))
  score <- rep(NA_real_, length(index))
  for (i in seq_along(index)) {
    k <- unname(root_of[as.character(lineage[index[i]])])
    if (is.na(k)) next
    got <- walk(i, k)
    at[i] <- got[1]
    score[i] <- got[2]
  }

  alive <- rep(TRUE, n_nodes)
  had_kids <- lengths(kids) > 0
  order_ <- which(!is.na(nodes$parent))
  order_ <- order_[order(-nodes$depth[order_], -order_)]
  splits <- data.frame(path = nodes$path[order_], depth = nodes$depth[order_], n = nodes$n[order_],
                       held = 0L, gain = 0, kept = TRUE, stringsAsFactors = FALSE)
  for (j in seq_along(order_)) {
    c <- order_[j]
    p <- nodes$parent[c]
    route <- which(!is.na(at))
    route <- route[vapply(at[route], function(a) p %in% anc[[a]], NA)]
    m <- sum(vapply(at[route], function(a) c %in% anc[[a]], NA))
    old_score <- own_score[, p]
    old_kids <- kids[[p]]
    own_score[, p] <- score_col(log_mix(own[p, ] + below[c, ], own_total[p] + below_total[c]))
    kids[[p]] <- setdiff(old_kids, c)
    new <- matrix(vapply(route, function(i) walk(i, p), numeric(2)), nrow = 2)
    gain <- sum(score[route]) - sum(new[2, ])
    keep <- gain > depth_penalty * nodes$depth[c] * max(m, 1)
    splits$held[j] <- m
    splits$gain[j] <- gain
    splits$kept[j] <- keep
    if (keep) {
      own_score[, p] <- old_score
      kids[[p]] <- old_kids
    } else {
      own[p, ] <- own[p, ] + below[c, ]
      own_total[p] <- own_total[p] + below_total[c]
      gone <- which(alive & vapply(anc, function(a) c %in% a, NA))
      node_members[[p]] <- sort(c(node_members[[p]], unlist(node_members[gone], use.names = FALSE)))
      node_members[gone] <- list(integer())
      alive[gone] <- FALSE
      at[route] <- as.integer(new[1, ])
      score[route] <- new[2, ]
    }
  }
  # The observations set aside join the nodes they end in.
  for (i in which(!is.na(at))) node_members[[at[i]]] <- c(node_members[[at[i]]], index[i])
  node_members <- lapply(node_members, sort)

  # Renumber what is left, keeping the order (breadth first, offshoots biggest first) and redrawing paths.
  keep_nodes <- which(alive)
  new_id <- match(seq_len(n_nodes), keep_nodes)
  out <- nodes[keep_nodes, , drop = FALSE]
  out$node <- seq_along(keep_nodes)
  out$parent <- new_id[out$parent]
  out$children <- tabulate(out$parent, nbins = nrow(out))
  out$status[had_kids[keep_nodes] & out$children == 0] <- "pruned"
  for (k in seq_len(nrow(out))) {
    p <- out$parent[k]
    if (is.na(p)) next
    rank <- sum(out$parent[seq_len(k)] == p, na.rm = TRUE)
    out$path[k] <- paste(out$path[p], rank, sep = ".")
  }
  rownames(out) <- NULL
  splits$path_after <- ifelse(splits$kept, out$path[new_id[order_]], NA_character_)
  list(nodes = out, node_members = node_members[keep_nodes], splits = splits)
}

# Weighted item counts of the observations in each node (rows) over a vocabulary of codes `tok`.
tree_counts <- function(node_members, obs_rows, tok, w, n_cols) {
  counts <- matrix(0, length(node_members), n_cols)
  total <- numeric(length(node_members))
  for (k in seq_along(node_members)) {
    rows <- unlist(obs_rows[node_members[[k]]], use.names = FALSE)
    if (length(rows) == 0) next
    total[k] <- sum(w[rows])
    rows <- rows[!is.na(tok[rows])]
    if (length(rows) > 0) {
      sums <- rowsum(w[rows], tok[rows], reorder = FALSE)
      counts[k, as.integer(rownames(sums))] <- sums[, 1]
    }
  }
  list(counts = counts, total = total)
}

# Place held-out observations in a grown tree and score them. Each starts at its lineage's node and moves
# down to the child whose item mix (the child and everything below it) predicts it best, as long as that
# beats the mix of the observations that stay with the node itself. Its score is the mean log predictive
# probability per weighted copy under the mix of the node it stops at (smoothed by `beta`).
tree_heldout <- function(nodes, node_members, held_index, lineage, obs_rows, token, w, beta) {
  n_vocab <- length(unique(token))
  # Only the items of held-out observations need a probability; totals run over every item.
  held_rows <- unlist(obs_rows[held_index], use.names = FALSE)
  vocab <- unique(token[held_rows])
  tok <- match(token, vocab)
  n_nodes <- nrow(nodes)
  # Weighted item counts of the observations that end in each node, then of each node's whole subtree.
  own <- matrix(0, n_nodes, length(vocab))
  own_total <- numeric(n_nodes)
  for (k in seq_len(n_nodes)) {
    rows <- unlist(obs_rows[node_members[[k]]], use.names = FALSE)
    if (length(rows) == 0) next
    own_total[k] <- sum(w[rows])
    rows <- rows[!is.na(tok[rows])]
    if (length(rows) > 0) {
      sums <- rowsum(w[rows], tok[rows], reorder = FALSE)
      own[k, as.integer(rownames(sums))] <- sums[, 1]
    }
  }
  below <- own
  below_total <- own_total
  for (k in rev(seq_len(n_nodes))) {
    p <- nodes$parent[k]
    if (!is.na(p)) {
      below[p, ] <- below[p, ] + below[k, ]
      below_total[p] <- below_total[p] + below_total[k]
    }
  }
  own_log <- log(own + beta) - log(own_total + beta * n_vocab)
  below_log <- log(below + beta) - log(below_total + beta * n_vocab)
  children <- split(seq_len(n_nodes), factor(nodes$parent, levels = seq_len(n_nodes)))
  root_of <- stats::setNames(which(is.na(nodes$parent)), nodes$lineage[is.na(nodes$parent)])

  out_node <- integer(length(held_index))
  out_score <- numeric(length(held_index))
  for (i in seq_along(held_index)) {
    rows <- obs_rows[[held_index[i]]]
    tw <- w[rows]
    tk <- tok[rows]
    score_with <- function(lp) sum(tw * lp[tk]) / sum(tw)
    # A lineage whose observations were all held out has no node: leave its held-out observations unplaced.
    k <- unname(root_of[as.character(lineage[held_index[i]])])
    if (is.na(k)) {
      out_node[i] <- NA_integer_
      out_score[i] <- NA_real_
      next
    }
    repeat {
      here <- score_with(own_log[k, ])
      kids <- children[[k]]
      if (length(kids) == 0) break
      there <- vapply(kids, function(c) score_with(below_log[c, ]), 0)
      if (max(there) <= here) break
      k <- kids[which.max(there)]
    }
    out_node[i] <- k
    out_score[i] <- score_with(own_log[k, ])
  }
  list(index = held_index, node = out_node, score = out_score)
}

#' Cut a lineage tree at one depth
#'
#' The group of each observation at `depth`: the path of its node at that depth, or of the node it ends in
#' when that is shallower. Depth 0 gives the lineages; depth 1 the first split, like [lineage_variants()].
#'
#' @param tree A `lineage_tree` from [lineage_tree()].
#' @param depth The depth to cut at (0 or more); `Inf` gives the node each observation ends in.
#' @return A data frame with `obs` and `group` (a path such as `"12.2"`).
#' @export
tree_cut <- function(tree, depth) {
  stopifnot(inherits(tree, "lineage_tree"), is.numeric(depth), length(depth) == 1, depth >= 0)
  path <- tree$obs$path
  if (is.finite(depth)) {
    parts <- strsplit(path[!is.na(path)], ".", fixed = TRUE)
    path[!is.na(path)] <- vapply(parts, function(p) paste(p[seq_len(min(length(p), depth + 1))],
                                                          collapse = "."), "")
  }
  data.frame(obs = tree$obs$obs, group = path, stringsAsFactors = FALSE)
}

#' @export
print.lineage_tree <- function(x, ...) {
  nodes <- x$nodes
  cat("Lineage tree:", sum(nodes$depth == 0), "lineages,", nrow(nodes), "nodes, deepest", max(nodes$depth), "\n")
  by_depth <- tapply(nodes$own, nodes$depth, sum)
  cat("Observations by depth:", paste(names(by_depth), by_depth, sep = ": ", collapse = ", "), "\n")
  why <- table(factor(nodes$status, c("small", "no_split", "gate", "max_rounds", "max_depth", "pruned")))
  cat("Why nodes stop:", paste(names(why), as.integer(why), sep = " ", collapse = ", "), "\n")
  invisible(x)
}
