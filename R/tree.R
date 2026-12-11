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
#' @section Lists between branches (`hybrid`):
#' By default a node that sheds offshoots keeps the observations no offshoot claimed as its own, so the
#' node's own observations are one more branch (often its main build). Some observations mix two branches
#' (a hybrid list that plays cards of both builds) and are forced into one of them. With `hybrid` set to a
#' number, the node's own observations become an explicit child too (its *core*, numbered with the
#' offshoots, biggest first), and each observation of the node is then given a posterior over the node's
#' children. Each child is modelled as independent copy features ("holds 1+ copies of item x in part p",
#' "2+ copies", ... up to 4), each with the child's Jeffreys-smoothed share and weighted by the item's and
#' part's weights, so a card a list lacks counts against a child that mostly plays it. The likelihood is
#' leave-one-out for the observation's own child and tempered by `evidence`, as in the sampler; the prior
#' is the child's size. An observation
#' whose best child has a posterior below `hybrid` stays with the node itself, before the children are
#' grown further. So with `hybrid` on, an observation that ends in an inner node is one that does not clearly
#' belong to any of its children. A child left with fewer than `min_size` observations gives them back to the
#' node; if fewer than two children would be left, no observation moves. `hybrid = 0` makes the core child
#' explicit but moves nothing. Tune `hybrid` blind, with [lineage_tune()] (held-out score and stability).
#'
#' @inheritParams lineage_variants
#' @param hybrid `NULL` (the default, off) or a posterior from 0 to 1: an observation whose best child's
#'   posterior is below it stays with the node (see the section on lists between branches).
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
#'
#' @return An object of class `lineage_tree`, a list with:
#' \describe{
#'   \item{`obs`}{One row per observation: `obs`, `lineage`, `node` (the deepest node that holds it, which
#'     can be an inner node), `depth` (that node's depth) and `path` (its path, such as `"12.2.1"`: lineage
#'     12, its second offshoot, and that offshoot's first) and `held_out`. `NA` where the lineage is `NA`.
#'     Held-out observations are placed as described under `heldout`.}
#'   \item{`nodes`}{One row per node: `node`, `parent` (`NA` for a lineage), `lineage`, `depth`, `path`,
#'     `n` (observations in the node and below it), `children` (offshoots), `status` (why the node stopped
#'     shedding offshoots: `"small"`, `"no_split"`, `"gate"`, `"max_rounds"` or `"max_depth"`), `own`
#'     (observations that end in the node itself) and a list column `signature`: the node's signature items
#'     against the rest of its parent (`item`, `share`, `share_other`; empty for lineages and with
#'     `gate = FALSE`). With `hybrid` set, also `core` (`TRUE` for a node's core child, which has the
#'     status its parent's last round gave and is not split again).}
#'   \item{`heldout`}{With `holdout`, one row per held-out observation: `obs`, `node` (where it was placed)
#'     and `score`. An observation starts at its lineage and moves down to the child whose item mix (the
#'     child and all below it) predicts it best, while that beats the mix of the observations that stay
#'     with the node itself; `score` is its mean log predictive probability per weighted copy under the
#'     mix of the node it stops at, smoothed by `beta`. `NULL` without `holdout`.}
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
                         hybrid = NULL) {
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
  if (!is.null(hybrid) && !(is.numeric(hybrid) && length(hybrid) == 1 && !is.na(hybrid) && hybrid >= 0 && hybrid <= 1)) {
    stop("`hybrid` must be NULL or a number from 0 to 1", call. = FALSE)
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
  # Held-out observations keep their lineage but take no part in growing the tree.
  fitted_lineage <- lineage
  fitted_lineage[is_held] <- NA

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

  # For `hybrid`: each observation's copy features, once each. A row with `count` copies of an item holds
  # features "1+ copies", "2+ copies", ... up to 4 (a playset; more copies count as 4), each weighted by the
  # item's and part's weights, so both cards played and copy counts are evidence.
  if (!is.null(hybrid)) {
    w_one <- lookup_weight(part, part_weights) * lookup_weight(item, item_weights)
    n_copies <- pmin(4L, as.integer(floor(as.numeric(data$count))))
    has <- n_copies > 0
    feat_row <- rep(which(has), n_copies[has])
    feat_level <- sequence(n_copies[has])
    feat_key <- paste(token[feat_row], feat_level, sep = "\r")
    feat_names <- unique(feat_key)
    feat_id <- match(feat_key, feat_names)
    feat_w <- numeric(length(feat_names))
    feat_w[feat_id] <- w_one[feat_row]
    obs_feat <- lapply(split(feat_id, factor(row_obs[feat_row], levels = seq_along(ids))), unique)
  }
  # Posterior of each observation over a node's children (`kids`, a list of member indices). Each child is a
  # product of independent Bernoulli features with Jeffreys-smoothed shares (leave-one-out for the child the
  # observation is in), so a feature an observation lacks counts against a child that mostly holds it. The
  # log-likelihood is tempered by `evidence`, as in the sampler, and the prior is the child's size. Returns
  # the observations that stay with the node (best child's posterior under `hybrid`) and the children
  # without them.
  hybrid_split <- function(kids) {
    members <- unlist(kids, use.names = FALSE)
    kid_of <- rep(seq_along(kids), lengths(kids))
    f <- obs_feat[members]
    vocab <- sort(unique(unlist(f, use.names = FALSE)))
    X <- matrix(0, length(members), length(vocab))
    X[cbind(rep(seq_along(members), lengths(f)), match(unlist(f, use.names = FALSE), vocab))] <- 1
    v <- feat_w[vocab]
    ll <- matrix(0, length(members), length(kids))
    for (k in seq_along(kids)) {
      mine <- kid_of == k
      n_k <- sum(mine)
      held_k <- colSums(X[mine, , drop = FALSE])
      # Observations of other children: shares from all of child k.
      p <- (held_k + 0.5) / (n_k + 1)
      ll[!mine, k] <- X[!mine, , drop = FALSE] %*% (v * log(p)) + (1 - X[!mine, , drop = FALSE]) %*% (v * log(1 - p))
      # Observations of child k: leave each one out (a feature it holds counts once less).
      p_held <- (held_k - 0.5) / n_k
      p_not <- (held_k + 0.5) / n_k
      l_held <- log(pmax(p_held, 1e-12))
      l_not <- log(pmax(1 - p_not, 1e-12))  # only where the observation lacks the feature, so held_k < n_k
      ll[mine, k] <- X[mine, , drop = FALSE] %*% (v * l_held) + (1 - X[mine, , drop = FALSE]) %*% (v * l_not)
      ll[, k] <- evidence * ll[, k] + log(n_k - mine)
    }
    ll <- ll - apply(ll, 1, max)
    post <- exp(ll) / rowSums(exp(ll))
    stay <- apply(post, 1, max) < hybrid
    kept <- lapply(seq_along(kids), function(k) members[kid_of == k & !stay])
    small <- lengths(kept) < min_size
    if (sum(!small) < 2) return(list(kids = kids, stay = integer(), moved = FALSE))
    stay_members <- sort(c(members[stay], unlist(kept[small], use.names = FALSE)))
    list(kids = kept, stay = stay_members, small = small, moved = TRUE)
  }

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
  roots <- as.integer(names(sizes))
  roots <- roots[order(-as.integer(sizes[as.character(roots)]), roots)]
  node_members <- lapply(roots, function(k) which(fitted_lineage == k))
  nodes <- data.frame(node = seq_along(roots), parent = NA_integer_, lineage = roots, depth = 0L,
                      path = as.character(roots), n = lengths(node_members), children = 0L,
                      status = NA_character_, stringsAsFactors = FALSE)
  node_sig <- rep(list(no_items), length(roots))
  node_core <- rep(FALSE, length(roots))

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
      kids <- got$offshoots
      kid_sig <- got$signature
      is_core <- rep(FALSE, length(kids))
      if (!is.null(hybrid)) {
        # The node's own observations become its core child; observations between children stay with it.
        kids <- c(list(got$own), kids)
        kid_sig <- c(list(no_items), kid_sig)
        is_core <- c(TRUE, is_core)
        hs <- hybrid_split(kids)
        node_members[[parent]] <- hs$stay
        if (hs$moved) {
          kids <- hs$kids[!hs$small]
          kid_sig <- kid_sig[!hs$small]
          is_core <- is_core[!hs$small]
        }
      }
      # Children numbered biggest first.
      ord <- order(-lengths(kids))
      kids <- kids[ord]
      first <- nrow(nodes) + 1L
      new <- data.frame(node = first + seq_along(kids) - 1L, parent = parent,
                        lineage = nodes$lineage[parent], depth = nodes$depth[parent] + 1L,
                        path = paste(nodes$path[parent], seq_along(kids), sep = "."),
                        n = lengths(kids), children = 0L, status = NA_character_,
                        stringsAsFactors = FALSE)
      if (!is.null(hybrid)) new$status[is_core[ord]] <- got$status
      nodes <- rbind(nodes, new)
      node_members <- c(node_members, kids)
      node_sig <- c(node_sig, kid_sig[ord])
      node_core <- c(node_core, is_core[ord])
      nodes$children[parent] <- length(kids)
      # A core child is what the node's own rounds could not split further: it is not grown again.
      frontier <- c(frontier, new$node[!is_core[ord]])
    }
  }

  # Every observation ends in the deepest node that holds it.
  home <- rep(NA_integer_, length(ids))
  for (k in seq_len(nrow(nodes))) home[node_members[[k]]] <- k
  nodes$own <- tabulate(home, nbins = nrow(nodes))
  heldout_table <- NULL
  if (any(is_held)) {
    placed <- tree_heldout(nodes, node_members, which(is_held & !is.na(lineage)), lineage, obs_rows, token,
                           row_weights(data, item_weights, part_weights), beta)
    home[placed$index] <- placed$node
    heldout_table <- data.frame(obs = ids[placed$index], node = placed$node, score = placed$score,
                                stringsAsFactors = FALSE)
  }
  obs_table <- data.frame(obs = ids, lineage = lineage, node = home, depth = nodes$depth[home],
                          path = nodes$path[home], held_out = is_held, stringsAsFactors = FALSE)
  nodes$signature <- node_sig
  if (!is.null(hybrid)) nodes$core <- node_core

  params <- list(item_weights = item_weights, part_weights = part_weights, max_depth = max_depth,
                 min_n = min_n, gate = gate, signature = signature, hi = hi, lo = lo,
                 regroup = regroup, regroup_share = regroup_share, max_rounds = max_rounds, alpha = alpha, carry = carry, evidence = evidence, base = base, split_merge = split_merge,
                 split_near = split_near, split_scans = split_scans, stop_after = stop_after,
                 slice_days = slice_days, half_life = half_life, beta = beta, min_mass = min_mass,
                 sweeps = sweeps, min_size = min_size, seed = seed, hybrid = hybrid)
  structure(list(obs = obs_table, nodes = nodes, heldout = heldout_table, params = params), class = "lineage_tree")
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
#' @param tree A `lineage_tree` from [lineage_tree()], or a `tree_consensus` from [tree_consensus()].
#' @param depth The depth to cut at (0 or more); `Inf` gives the node each observation ends in.
#' @return A data frame with `obs` and `group` (a path such as `"12.2"`).
#' @export
tree_cut <- function(tree, depth) {
  stopifnot(inherits(tree, c("lineage_tree", "tree_consensus")), is.numeric(depth), length(depth) == 1, depth >= 0)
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
  why <- table(factor(nodes$status, c("small", "no_split", "gate", "max_rounds", "max_depth")))
  cat("Why nodes stop:", paste(names(why), as.integer(why), sep = " ", collapse = ", "), "\n")
  invisible(x)
}
