#' Bayesian hierarchical clustering, inside each lineage or over all
#' observations
#'
#' `lineage_bhc()` builds a tree bottom-up by Bayesian hierarchical clustering
#' (BHC; Heller and Ghahramani 2005). Every merge k gets a posterior probability
#' `r_k` that its observations form one cluster rather than the split the tree
#' below it proposes. A tree is cut where `r_k` falls below 0.5, so each branch
#' stops at its own depth with no labels involved.
#'
#' @section The likelihood:
#' An item is a feature, and an observation's *level* for it is its copy count,
#' capped at `levels - 1` (level 0: the observation lacks it). Features are
#' independent. Within a cluster the levels of feature f are categorical with
#' probabilities drawn from Dirichlet(`base` x m_f), where m_f is the feature's
#' pooled level mix in the group being clustered (smoothed by `beta`). The prior
#' is centred on the pooled mix, as [lineage_variants()] centres a variant on
#' its lineage, so only features that set a cluster apart count as evidence.
#' Each feature's log marginal is multiplied by its weight (item weight x part
#' weight).
#'
#' @section Time:
#' With `carry > 0` the cluster's observations are taken slice by slice
#' (`slice_days`), and slice t's levels have prior `base` x m_f + `carry` x h_f,
#' where h_f is the cluster's own level mix of earlier slices, halved every
#' `half_life` days and rescaled to total 1, as [lineage_fit()] carries a
#' lineage's mix. A cluster that drifts slowly then stays one cluster, while one
#' that changes in a step splits. The likelihood is still a function of the set
#' alone, so BHC is unchanged. With `carry = 0` dates are ignored.
#'
#' @section Depth:
#' BHC trees are binary, so a group of several sibling branches comes out as a
#' chain of binary splits. A split node's *strength* is its log Bayes factor for
#' the split, `log p(D_i|T_i) + log p(D_j|T_j) - log f(D_k)`, per observation of
#' its smaller side. A split child is folded into its parent's level when its
#' strength is at least `rho` times the strength of the split that opened that
#' level; a much weaker split starts a deeper level. With `rho = Inf` every
#' split is its own level; with `rho = 0` the tree is flat.
#'
#' @section Large groups:
#' Exact BHC costs about n^2 likelihood evaluations. For a group larger than
#' `exact_max`, randomized BHC (Heller and Ghahramani 2005b) is used: exact BHC
#' on `exact_max` observations drawn at random, its top split extended to the
#' rest by predictive likelihood, and both sides handled the same way. BHC's
#' quantities are then computed exactly on the resulting tree. A set whose
#' sample has no split with `min_size` observations on each side is clustered
#' exactly if it holds at most 2 x `exact_max` observations, and is otherwise
#' cut into two random halves, each handled the same way.
#'
#' @section Speed:
#' Candidate merges are scored on `options(lineagedp.threads = k)` threads
#' (default 1); the tree is the same for any `k`, bit for bit. With the temporal
#' likelihood each cluster caches its running log f per slice, so a pair only
#' recomputes the slices from the later cluster's first slice on (also bit for
#' bit). `options(lineagedp.bhc_fast = TRUE)` also rearranges the temporal
#' likelihood's terms (terms that cancel are dropped and lgamma differences of
#' small counts are taken as log rising products). This is equal in exact
#' arithmetic and changes log r only by rounding (about 1e-10 on MTGO Standard),
#' at about 4x less time per thread. On 4,000 MTGO lists (randomized BHC,
#' `exact_max = 1500`) the run went from 932 s to 185 s on 4 threads, and to 53
#' s with `lineagedp.bhc_fast`, with the same tree.
#'
#' @param data Data frame with columns `obs`, `item`, `count` and optionally
#'   `part`.
#' @param date Dates, named by observation (or in the order of
#'   `unique(data$obs)`). Needed with `carry > 0`.
#' @param fit Optional [lineage_fit()] or data frame with `obs` and `lineage`:
#'   cluster inside each lineage, whose path then starts with the lineage.
#'   `NULL` clusters all observations together.
#' @param item_weights,part_weights Named weight vectors, as in [lineage_fit()].
#' @param alpha BHC's Dirichlet process concentration.
#' @param base Prior strength of each feature's level mix.
#' @param beta Smoothing of the pooled level mix m_f.
#' @param levels Number of levels (copy counts 0 to `levels - 1`, higher counts
#'   capped), 2 to 8.
#' @param carry,half_life,slice_days The temporal likelihood (see the section on
#'   time).
#' @param rho Depth rule (see the section on depth).
#' @param min_size Clusters smaller than this stay with their parent node.
#' @param exact_max Largest group clustered exactly; a whole number of at least
#'   2 x `min_size`.
#' @param holdout Optional logical vector by observation: left out of the tree,
#'   then placed and scored.
#' @param seed Seed for randomized BHC.
#' @param rng The sampler's random number generator: `"mersenne-twister"` (R's
#'   default generator) or `"mulberry32"` (the one of versions up to 0.4.1); see
#'   the Random numbers section of [lineage_fit()].
#' @return An object of class `lineage_bhc`: `obs` (`obs`, `lineage`, `node`,
#'   `depth`, `path`, `cluster`, `held_out`), `nodes` (`node`, `parent`,
#'   `group`, `depth`, `path`, `n`, `children`, `logr`, `strength`), `heldout`
#'   (`obs`, `node`, `score`, the log predictive under the cluster it is placed
#'   in, per observation), and `params`.
#' @examples
#' sim <- simulate_lineages(weeks = 6, obs_per_week = 30, seed = 2)
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' # Cluster inside each lineage of the fit, with the temporal likelihood.
#' b <- lineage_bhc(
#'   sim$data,
#'   date = setNames(sim$info$date, sim$info$obs),
#'   fit = fit,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights,
#'   carry = 5,
#'   min_size = 5
#' )
#' b
#' head(b$obs)
#' @export
lineage_bhc <- function(
  data,
  date = NULL,
  fit = NULL,
  item_weights = NULL,
  part_weights = NULL,
  alpha = 1,
  base = 2,
  beta = 0.5,
  levels = 5,
  carry = 0,
  half_life = 7,
  slice_days = 7,
  rho = 0.5,
  min_size = 5,
  exact_max = 1500,
  holdout = NULL,
  seed = 1,
  rng = c("mersenne-twister", "mulberry32")
) {
  rng <- match.arg(rng)
  stopifnot(
    is.data.frame(data),
    all(c("obs", "item", "count") %in% names(data))
  )
  for (arg in c("alpha", "base", "beta", "half_life", "slice_days")) {
    v <- get(arg)
    if (!(is.numeric(v) && length(v) == 1 && is.finite(v) && v > 0)) {
      stop("`", arg, "` must be one positive number", call. = FALSE)
    }
  }
  if (!(is.numeric(carry) && length(carry) == 1 && carry >= 0)) {
    stop("`carry` must be 0 or more", call. = FALSE)
  }
  if (!(levels %in% 2:8)) {
    stop("`levels` must be 2 to 8", call. = FALSE)
  }
  # Randomized BHC needs a sample big enough to hold a split with min_size
  # observations on each side.
  if (
    !(is.numeric(exact_max) &&
      length(exact_max) == 1 &&
      is.finite(exact_max) &&
      exact_max == floor(exact_max) &&
      exact_max >= 2 * max(1, min_size))
  ) {
    stop(
      "`exact_max` must be a whole number of at least 2 x `min_size`",
      call. = FALSE
    )
  }
  check_seed(seed, rng)
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  ids <- unique(as.character(data$obs))
  n <- length(ids)
  is_held <- if (is.null(holdout)) {
    rep(FALSE, n)
  } else {
    as.logical(per_obs(holdout, ids, "holdout"))
  }
  group <- if (is.null(fit)) {
    rep(1L, n)
  } else {
    lin <- lineage_table(fit)
    as.integer(lin$lineage[match(ids, as.character(lin$obs))])
  }
  slice <- rep(0L, n)
  if (carry > 0) {
    if (is.null(date)) {
      stop("`date` is needed with `carry > 0`", call. = FALSE)
    }
    d <- tryCatch(as.Date(per_obs(date, ids, "date")), error = function(e) {
      stop("`date` must be dates or \"YYYY-MM-DD\" strings", call. = FALSE)
    })
    if (anyNA(d)) {
      stop(
        "every observation needs a date with `carry > 0` (observation ",
        ids[which(is.na(d))[1]],
        " has none)",
        call. = FALSE
      )
    }
    slice <- as.integer(floor(as.numeric(d - min(d)) / slice_days))
  }

  # Features and levels
  w_row <- lookup_weight(row_parts(data), part_weights) *
    lookup_weight(as.character(data$item), item_weights)
  key <- paste(row_parts(data), as.character(data$item), sep = "\r")
  keep <- w_row > 0 & as.numeric(data$count) > 0
  agg <- stats::aggregate(
    list(count = as.numeric(data$count[keep])),
    list(obs = match(as.character(data$obs[keep]), ids), key = key[keep]),
    sum
  )
  feats <- sort(unique(agg$key))
  fw <- tapply(w_row[keep], key[keep], max)[feats]
  agg$f <- match(agg$key, feats) - 1L
  agg$lev <- pmin(pmax(1L, as.integer(round(agg$count))), levels - 1L)
  by_obs <- split(seq_len(nrow(agg)), factor(agg$obs, levels = seq_len(n)))
  tok <- lapply(by_obs, function(r) agg$f[r])
  lev <- lapply(by_obs, function(r) agg$lev[r])
  V <- length(feats)
  delta <- if (carry > 0) 0.5^(slice_days / half_life) else 1

  prior_for <- function(members) {
    cnt <- matrix(0, V, levels)
    r <- unlist(by_obs[members], use.names = FALSE)
    if (length(r)) {
      tab <- tapply(
        rep(1, length(r)),
        list(agg$f[r] + 1L, agg$lev[r] + 1L),
        sum
      )
      ri <- as.integer(rownames(tab))
      ci <- as.integer(colnames(tab))
      tab[is.na(tab)] <- 0
      cnt[ri, ci] <- tab
    }
    cnt[, 1] <- length(members) - rowSums(cnt)
    m <- (cnt + beta) / (length(members) + levels * beta)
    as.numeric(t(m * base))
  }

  groups <- sort(unique(group[!is.na(group)]))
  obs_node <- rep(NA_character_, n)
  obs_cluster <- rep(NA_character_, n)
  node_rows <- list()
  held_rows <- list()
  for (g in groups) {
    fitted <- which(group == g & !is_held)
    if (length(fitted) == 0) {
      next
    }
    pr <- prior_for(fitted)
    trees <- with_sampler_rng(
      rng,
      seed,
      bhc_cpp(
        tok,
        lev,
        slice,
        as.numeric(fw),
        pr,
        as.integer(levels),
        list(fitted - 1L),
        alpha,
        carry,
        delta,
        if (length(fitted) > exact_max) as.integer(exact_max) else 0L,
        mulberry_seed(rng, seed),
        isTRUE(getOption("lineagedp.bhc_fast", FALSE)),
        as.integer(max(1, min_size))
      )
    )
    res <- trees[[1]]
    tr <- bhc_shape(
      res,
      fitted,
      rho = rho,
      min_size = min_size,
      prefix = if (is.null(fit)) NULL else as.character(g)
    )
    obs_node[fitted] <- tr$obs_path
    obs_cluster[fitted] <- tr$obs_cluster
    tr$nodes$group <- g
    node_rows[[length(node_rows) + 1]] <- tr$nodes
    held <- which(group == g & is_held)
    if (length(held)) {
      held_rows[[length(held_rows) + 1]] <- bhc_place(
        tr,
        held,
        tok,
        lev,
        fw,
        pr,
        levels,
        ids
      )
      obs_node[held] <- held_rows[[length(held_rows)]]$node
    }
  }
  nodes <- do.call(rbind, node_rows)
  heldout <- if (length(held_rows)) do.call(rbind, held_rows) else NULL
  structure(
    list(
      obs = data.frame(
        obs = ids,
        lineage = group,
        node = obs_node,
        depth = ifelse(
          is.na(obs_node),
          NA,
          lengths(strsplit(obs_node, ".", fixed = TRUE)) - !is.null(fit)
        ),
        path = obs_node,
        cluster = obs_cluster,
        held_out = is_held,
        stringsAsFactors = FALSE
      ),
      nodes = nodes,
      heldout = heldout,
      params = list(
        alpha = alpha,
        base = base,
        beta = beta,
        levels = levels,
        carry = carry,
        half_life = half_life,
        slice_days = slice_days,
        rho = rho,
        min_size = min_size,
        exact_max = exact_max,
        seed = seed,
        rng = rng,
        within_lineage = !is.null(fit)
      )
    ),
    class = "lineage_bhc"
  )
}

# Turn a binary BHC tree into a multiway tree of paths. `res` is bhc_cpp's
# output for one group; `members` the 1-based observations of the group, in the
# order passed (leaf id = members - 1).
bhc_shape <- function(res, members, rho, min_size, prefix = NULL) {
  root <- res$root
  if (length(res$id) == 0) {
    p <- if (is.null(prefix)) "1" else prefix
    return(list(
      obs_path = p,
      obs_cluster = p,
      nodes = data.frame(
        node = p,
        parent = NA,
        depth = 0L,
        path = p,
        n = 1L,
        children = 0L,
        logr = NA_real_,
        strength = NA_real_,
        stringsAsFactors = FALSE
      ),
      members = list(members - 1L),
      kids = list(character()),
      node_members = stats::setNames(list(members), p)
    ))
  }
  # arrays indexed by node id + 1
  M <- max(c(res$id, res$left, res$right, members - 1L)) + 1L
  internal <- logical(M)
  L <- R <- integer(M)
  N <- rep(1L, M)
  LP <- LR <- LF <- numeric(M)
  ii <- res$id + 1L
  internal[ii] <- TRUE
  L[ii] <- res$left
  R[ii] <- res$right
  N[ii] <- res$n
  LP[ii] <- res$logp
  LR[ii] <- res$logr
  LF[ii] <- res$logf
  LP[members] <- res$leaf_logf
  # leaf order by one depth-first pass, and each node's range in it
  ord <- integer(0)
  lo <- hi <- integer(M)
  st <- root
  first <- TRUE
  visit <- integer(M)
  stack <- c(root)
  pos <- 0L
  while (length(stack)) {
    x <- stack[length(stack)]
    if (!internal[x + 1L]) {
      stack <- stack[-length(stack)]
      pos <- pos + 1L
      ord[pos] <- x
      lo[x + 1L] <- hi[x + 1L] <- pos
    } else if (visit[x + 1L] == 0L) {
      visit[x + 1L] <- 1L
      lo[x + 1L] <- pos + 1L
      stack <- c(stack, R[x + 1L], L[x + 1L])
    } else {
      stack <- stack[-length(stack)]
      hi[x + 1L] <- pos
    }
  }
  sz <- function(x) N[x + 1L]
  logp_of <- function(x) LP[x + 1L]
  is_split <- function(x) internal[x + 1L] && LR[x + 1L] < log(0.5)
  strength <- function(x) {
    (LP[L[x + 1L] + 1L] + LP[R[x + 1L] + 1L] - LF[x + 1L]) /
      min(N[L[x + 1L] + 1L], N[R[x + 1L] + 1L])
  }
  leaves_of <- function(x) ord[lo[x + 1L]:hi[x + 1L]]
  pos_of <- match(seq_len(M) - 1L, members - 1L)
  # children of a level opened by split node x: unfold split children whose
  # strength >= rho * s0
  level_children <- function(x, s0) {
    out <- list()
    for (ch in c(L[x + 1L], R[x + 1L])) {
      if (is_split(ch) && is.finite(rho) && strength(ch) >= rho * s0) {
        out <- c(out, level_children(ch, s0))
      } else {
        out <- c(out, list(ch))
      }
    }
    out
  }
  obs_path <- character(length(members))
  obs_cluster <- character(length(members))
  rows <- list()
  node_members <- list()
  assign_obs <- function(leaf_ids, p) obs_path[pos_of[leaf_ids + 1L]] <<- p
  walk <- function(x, p, parent, depth) {
    lv <- leaves_of(x)
    node_members[[p]] <<- members[pos_of[lv + 1L]]
    if (!is_split(x)) {
      assign_obs(lv, p)
      obs_cluster[pos_of[lv + 1L]] <<- p
      rows[[length(rows) + 1]] <<- data.frame(
        node = p,
        parent = parent,
        depth = depth,
        path = p,
        n = length(lv),
        children = 0L,
        logr = if (internal[x + 1L]) LR[x + 1L] else 0,
        strength = NA_real_,
        stringsAsFactors = FALSE
      )
      return(invisible())
    }
    s0 <- strength(x)
    kids <- level_children(x, s0)
    kn <- vapply(kids, function(y) sz(y), 1L)
    kids <- kids[order(-kn)]
    kn <- sort(kn, decreasing = TRUE)
    big <- kn >= min_size
    # small children stay with this node
    own <- unlist(lapply(kids[!big], leaves_of))
    if (length(own)) {
      assign_obs(own, p)
      obs_cluster[pos_of[own + 1L]] <<- paste0(p, "*")
    }
    rows[[length(rows) + 1]] <<- data.frame(
      node = p,
      parent = parent,
      depth = depth,
      path = p,
      n = length(lv),
      children = sum(big),
      logr = LR[x + 1L],
      strength = s0,
      stringsAsFactors = FALSE
    )
    j <- 0
    for (i in which(big)) {
      j <- j + 1
      walk(kids[[i]], paste(p, j, sep = "."), p, depth + 1L)
    }
  }
  if (is.null(prefix)) {
    # all observations: the root's children are the top level
    if (!is_split(root)) {
      walk(root, "1", NA, 1L)
    } else {
      s0 <- strength(root)
      kids <- level_children(root, s0)
      kn <- vapply(kids, function(y) sz(y), 1L)
      kids <- kids[order(-kn)]
      for (j in seq_along(kids)) {
        walk(kids[[j]], as.character(j), NA, 1L)
      }
    }
  } else {
    walk(root, prefix, NA, 0L)
  }
  nodes <- do.call(rbind, rows)
  list(
    obs_path = obs_path,
    obs_cluster = obs_cluster,
    nodes = nodes,
    node_members = node_members
  )
}

# Place held-out observations: from the top, move to the child whose
# observations (all below it) predict the observation best, until a node without
# children. Score: log predictive under that node.
bhc_place <- function(tr, held, tok, lev, fw, pr, levels, ids) {
  nodes <- tr$nodes
  kids <- split(nodes$node, factor(nodes$parent, levels = nodes$node))
  tops <- nodes$node[is.na(nodes$parent)]
  cur <- rep(NA_character_, length(held))
  score <- rep(NA_real_, length(held))
  pred <- function(cands, who) {
    m <- bhc_predict_cpp(
      tok,
      lev,
      as.numeric(fw),
      pr,
      as.integer(levels),
      lapply(cands, function(cn) tr$node_members[[cn]] - 1L),
      held[who] - 1L
    )
    m
  }
  # first step: among the top nodes
  m <- pred(tops, seq_along(held))
  b <- max.col(m, ties.method = "first")
  cur <- tops[b]
  score <- m[cbind(seq_along(held), b)]
  repeat {
    moved <- FALSE
    for (nd in unique(cur)) {
      ch <- kids[[nd]]
      if (length(ch) == 0) {
        next
      }
      who <- which(cur == nd)
      m <- pred(ch, who)
      b <- max.col(m, ties.method = "first")
      cur[who] <- ch[b]
      score[who] <- m[cbind(seq_along(who), b)]
      moved <- TRUE
    }
    if (!moved) break
  }
  data.frame(
    obs = ids[held],
    node = cur,
    score = score,
    stringsAsFactors = FALSE
  )
}

#' @export
print.lineage_bhc <- function(x, ...) {
  o <- x$obs[!is.na(x$obs$path), ]
  cat(
    "<lineage_bhc>",
    nrow(o),
    "observations,",
    nrow(x$nodes),
    "nodes, max depth",
    max(o$depth, na.rm = TRUE),
    "\n"
  )
  if (!is.null(x$heldout)) {
    cat("held-out score", round(mean(x$heldout$score), 3), "per observation\n")
  }
  invisible(x)
}
