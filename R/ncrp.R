#' Fit the temporal nested CRP: lineages as a tree of unknown depth
#'
#' A tree-structured version of [lineage_fit()]. Where [lineage_fit()] has one
#' level of lineages (and [lineage_variants()] a second, fixed one),
#' `lineage_ncrp()` lets the data decide how deep the tree goes. Every node
#' below the root is a lineage in [lineage_fit()]'s sense: it carries its item
#' mix from slice to slice, rescaled to a fixed total of `carry` weighted
#' copies, its size decays with `half_life`, and it closes for good when its
#' decayed size falls below `min_mass`.
#'
#' @section The tree prior:
#' Each node keeps two decayed counts: observations that stopped at it and
#' observations that passed through it to a child. An observation walks down
#' from the root. At each node it stops with probability `(stopped +
#' stop_strength * stop) / (stopped + passed + stop_strength)`; otherwise it
#' goes on to a child with weight equal to the child's size, or to a new child
#' with weight `gamma * lambda^(d - 1)` at depth `d`. At the root it always goes
#' on, and at `max_depth` it always stops. An observation can therefore sit at
#' an inner node: in SARS-CoV-2 a genome can be plain BA.2 rather than one of
#' its sublineages. With `max_depth = 1` the prior is [lineage_fit()]'s Chinese
#' restaurant process with `alpha = gamma`.
#'
#' @section Inheritance:
#' A new child of a node starts from the parent's carried item mix with strength
#' `base` (plus `beta` smoothing), so it pays only for the items it adds. A new
#' child of the root starts flat, as a new lineage does in [lineage_fit()].
#'
#' @section Names as paths:
#' `label` can give each observation a name that is a path: a character vector
#' of dotted names (split on `label_sep`, see [parse_paths()]) or a list of
#' character vectors, one level per element. A name level counts as evidence at
#' the node of the same depth on the observation's path, with weight
#' `label_weight` and smoothing `label_beta`. A name level deeper than where the
#' observation stops is scored as at a new node, one over the number of names at
#' that depth, so stopping above where the name says has a cost. A coarse name
#' (fewer levels than the tree) says nothing about the levels below it. Name
#' levels seen fewer than `min_label` times are ignored.
#'
#' @section Anchored top level:
#' `top` fixes each observation's top-level lineage, for example to the lineages
#' of a [lineage_fit()] (pass the fit itself). The walk then goes from the root
#' straight to that lineage's node, and only the levels below it are sampled. A
#' top-level node opens in the first slice with its observations and stays open
#' while later slices still have some, whatever its decayed size. Observations
#' whose `top` is `NA` walk from the root as usual, and can open new top-level
#' lineages. Split-merge never acts at the root, so it never moves an
#' observation between anchored lineages.
#'
#' @section Tree moves:
#' With `split_merge` above 0, each sweep is followed by that many Jain-Neal
#' proposals adapted to the tree: split part of a node's observations into a new
#' child ("split down"), or fold a child opened in this slice back into its
#' parent ("merge up").
#'
#' @inheritParams lineage_fit
#' @param min_label A label needs at least this many observations to be used.
#' @param label Optional names as paths: a character vector of dotted names, or
#'   a list of character vectors (one element per level), laid out like `date`.
#' @param label_sep Separator of the levels in a character `label`.
#' @param alias Optional named character vector to expand the first level of
#'   each name before splitting (see [parse_paths()]); for Pango names, the
#'   alias key.
#' @param top Optional fixed top-level lineage of each observation (any labels,
#'   `NA`: not fixed), laid out like `date`. A [lineage_fit()] object is also
#'   accepted: its lineages are used.
#' @param gamma Weight of a new child of the root (a new top-level lineage).
#' @param lambda Factor on `gamma` for each level down.
#' @param stop Prior share of observations that stop at a node rather than going
#'   on to a child.
#' @param stop_strength Strength of that prior, in observations.
#' @param stop_carry The decayed stop and pass counts a node carries into a
#'   slice are scaled down to this total, if larger, when they set its stop
#'   probability, as `carry` caps the strength of the item mix. Then where this
#'   slice's observations stop is mostly up to this slice. `NULL`: no cap.
#' @param base Strength of the parent's mix as a new child's prior.
#' @param max_depth Deepest level of the tree.
#' @param split_merge Split-merge proposals after each sweep (0: none).
#' @param split_scans Restricted Gibbs scans that set up each proposal.
#' @param stop_after A slice stops once no observation has moved for this many
#'   sweeps (0: run every sweep).
#' @param holdout Optional logical, per observation: leave these out and score
#'   them by their log predictive probability (items and tree only), before
#'   (`ahead`) and after (`within`) their slice.
#' @return A `lineage_ncrp` object, a list with
#'   \item{`obs`}{One row per observation: `obs`, `date`, `slice`, `node`,
#'     `depth`, and `path`, the node ids from the top level down to the
#'     observation's node, joined by `"."`.}
#'   \item{`nodes`}{One row per node ever opened: `node`, `parent` (0: the
#'     root), `depth`, `born`, `died` (the slice it closed in, `NA` if still
#'     open), `n` (observations that stopped at it).}
#'   \item{`node_slices`}{One row per node and slice with stopped observations:
#'   `slice`, `node`, `n`.}
#'   \item{`slices`}{One row per slice: `slice`, `from`, `n`, `nodes` (open at
#'   the end of the slice).}
#'   \item{`heldout`}{With `holdout`: `obs`, `ahead`, `within`.}
#'   \item{`split_merge`}{Tried and accepted split-down and merge-up moves.}
#'   \item{`params`}{The settings.}
#' @seealso [ncrp_cut()] to cut the tree at a depth, [simulate_tree()] for data
#'   with a known tree.
#' @examples
#' sim <- simulate_tree(weeks = 16, per_week = 100, seed = 2)
#' fit <- lineage_ncrp(sim$data, setNames(sim$info$date, sim$info$obs),
#'                     split_merge = 10, sweeps = 15, seed = 1)
#' fit
#' # Agreement with the true top-level lineages.
#' top <- ncrp_cut(fit, 1)
#' adjusted_rand(top$obs$lineage, vapply(sim$info$path, `[`, character(1), 1))
#' @export
lineage_ncrp <- function(
  data,
  date,
  label = NULL,
  label_sep = ".",
  alias = NULL,
  top = NULL,
  item_weights = NULL,
  part_weights = NULL,
  carry = 300,
  half_life = 7,
  slice_days = 7,
  origin = NULL,
  gamma = 3,
  lambda = 1,
  stop = 0.5,
  stop_strength = 1,
  stop_carry = 10,
  base = 100,
  beta = 0.03,
  max_depth = 8,
  label_weight = 1,
  label_beta = 0.5,
  min_label = 5,
  min_mass = 0.05,
  sweeps = 30,
  stop_after = 3,
  split_merge = 0,
  split_scans = 2,
  holdout = NULL,
  seed = 1,
  rng = c("mersenne-twister", "mulberry32")
) {
  rng <- match.arg(rng)
  check_seed(seed, rng)
  for (arg in c(
    "carry",
    "half_life",
    "slice_days",
    "gamma",
    "lambda",
    "stop_strength",
    "base",
    "beta",
    "label_beta",
    "min_mass"
  )) {
    v <- get(arg)
    if (!(is.numeric(v) && length(v) == 1 && is.finite(v) && v > 0)) {
      stop("`", arg, "` must be one positive number", call. = FALSE)
    }
  }
  if (!(is.numeric(stop) && length(stop) == 1 && stop > 0 && stop < 1)) {
    stop("`stop` must be a share between 0 and 1", call. = FALSE)
  }
  if (
    !(is.numeric(label_weight) &&
      length(label_weight) == 1 &&
      label_weight >= 0)
  ) {
    stop("`label_weight` must be one number of 0 or more", call. = FALSE)
  }
  for (arg in c("max_depth", "sweeps")) {
    v <- get(arg)
    if (!(is.numeric(v) && length(v) == 1 && v >= 1 && v == floor(v))) {
      stop("`", arg, "` must be one whole number of 1 or more", call. = FALSE)
    }
  }
  for (arg in c("stop_after", "split_merge", "split_scans", "min_label")) {
    v <- get(arg)
    if (!(is.numeric(v) && length(v) == 1 && v >= 0 && v == floor(v))) {
      stop("`", arg, "` must be one whole number of 0 or more", call. = FALSE)
    }
  }
  item_weights <- check_weights(item_weights, "item_weights")
  part_weights <- check_weights(part_weights, "part_weights")

  ids <- unique(as.character(data$obs))
  n <- length(ids)
  if (n == 0) {
    stop("`data` has no rows", call. = FALSE)
  }
  dates <- as.Date(per_obs(date, ids, "date"))
  if (anyNA(dates)) {
    stop("every observation needs a date", call. = FALSE)
  }

  # names as paths: one id per level, numbered within each depth; rare levels
  # are -1
  paths <- if (is.null(label)) {
    vector("list", n)
  } else {
    lab <- per_obs(label, ids, "label")
    if (is.list(lab)) {
      lapply(lab, function(p) as.character(unlist(p)))
    } else {
      parse_paths(lab, sep = label_sep, alias = alias)
    }
  }
  paths <- lapply(paths, function(p) if (is.null(p)) character(0) else p)
  g <- lengths(paths)
  Dn <- min(max(c(0L, g)), max_depth + 50L)
  Ld <- integer(Dn)
  name_ids <- lapply(paths, function(p) rep(-1L, length(p)))
  levels_used <- vector("list", Dn)
  for (d in seq_len(Dn)) {
    has <- which(g >= d)
    key <- vapply(
      paths[has],
      function(p) paste(p[seq_len(d)], collapse = "\r"),
      ""
    )
    tab <- table(key)
    keep <- names(tab)[tab >= min_label]
    keep <- keep[order(-as.integer(tab[keep]), keep, method = "radix")]
    Ld[d] <- length(keep)
    m <- match(key, keep) - 1L
    for (k in seq_along(has)) {
      if (!is.na(m[k])) name_ids[[has[k]]][d] <- m[k]
    }
    levels_used[[d]] <- gsub("\r", label_sep, keep, fixed = TRUE)
  }
  name_ptr <- c(0L, cumsum(lengths(name_ids)))

  top_id <- integer(0)
  if (!is.null(top)) {
    if (inherits(top, "lineage_fit")) {
      if (!all(c("obs", "lineage") %in% names(top$obs))) {
        stop("`top` fit has no `obs` table with lineages", call. = FALSE)
      }
      top <- setNames(top$obs$lineage, as.character(top$obs$obs))
    }
    tv <- as.character(per_obs(top, ids, "top"))
    top_id <- match(tv, unique(tv[!is.na(tv)])) - 1L
    top_id[is.na(top_id)] <- -1L
  }

  held <- if (is.null(holdout)) {
    logical(0)
  } else {
    as.logical(per_obs(holdout, ids, "holdout"))
  }
  # An NA would be held out by the sampler (NA is true in C++) but listed with
  # obs NA in `heldout`.
  if (anyNA(held)) {
    stop("`holdout` must be TRUE or FALSE for every observation", call. = FALSE)
  }
  t0 <- min(as.numeric(dates))
  if (!is.null(origin)) {
    od <- as.numeric(as.Date(origin))
    t0 <- od + floor((t0 - od) / slice_days) * slice_days
  }
  x <- row_weights(data, item_weights, part_weights)
  token <- paste(row_parts(data), as.character(data$item), sep = "\r")

  out <- with_sampler_rng(
    rng,
    seed,
    dp_ncrp_cpp(
      row_obs = match(as.character(data$obs), ids) - 1L,
      row_key = token,
      row_x = x,
      n = n,
      name_ptr = as.integer(name_ptr),
      name_idx = as.integer(unlist(name_ids)),
      Ld_in = as.integer(Ld),
      top_in = top_id,
      day = as.numeric(dates),
      held_in = held,
      t0 = t0,
      slice_days = slice_days,
      half_life = half_life,
      tight = carry,
      gamma = gamma,
      lambda = lambda,
      nu = stop,
      stop_strength = stop_strength,
      stop_carry = if (is.null(stop_carry)) 0 else stop_carry,
      base = base,
      beta = beta,
      label_weight = label_weight,
      label_beta = label_beta,
      max_depth = as.integer(max_depth),
      min_mass = min_mass,
      sweeps = as.integer(sweeps),
      stop_after = as.integer(stop_after),
      split_merge = as.integer(split_merge),
      sm_scans = as.integer(split_scans),
      mulberry_seed = mulberry_seed(rng, seed)
    )
  )

  # node table; nodes renumbered 1, 2, ... in the order they were opened, root
  # 0; only nodes that ever held an observation at the end of a slice, or lead
  # to one, are kept
  N <- length(out$parent)
  used <- rep(FALSE, N)
  used[unique(c(out$z[out$z >= 0], out$st_node)) + 1L] <- TRUE
  for (u in rev(seq_len(N))) {
    if (used[u] && out$parent[u] >= 0) used[out$parent[u] + 1L] <- TRUE
  }
  used[1] <- TRUE
  newid <- cumsum(used) - 1L
  keep <- which(used)[-1]
  nn <- tabulate(newid[out$z[out$z >= 0] + 1L], nbins = length(keep))
  nodes <- data.frame(
    node = newid[keep],
    parent = newid[out$parent[keep] + 1L],
    depth = out$depth[keep],
    born = out$born[keep] + 1L,
    died = ifelse(out$died[keep] < 0, NA, out$died[keep] + 1L),
    n = nn
  )
  path_of <- character(length(keep) + 1L)
  for (k in seq_along(keep)) {
    p <- nodes$parent[k]
    path_of[k + 1L] <- if (p == 0) {
      as.character(nodes$node[k])
    } else {
      paste0(path_of[p + 1L], ".", nodes$node[k])
    }
  }
  zz <- rep(NA_integer_, n)
  zz[out$z >= 0] <- newid[out$z[out$z >= 0] + 1L]
  obs <- data.frame(
    obs = ids,
    date = dates,
    slice = out$slice + 1L,
    node = zz,
    depth = ifelse(is.na(zz), NA_integer_, nodes$depth[match(zz, nodes$node)]),
    path = ifelse(is.na(zz), NA_character_, path_of[zz + 1L]),
    stringsAsFactors = FALSE
  )
  if (!is.null(label)) {
    obs$label <- vapply(paths, paste, "", collapse = label_sep)
  }
  if (!is.null(top)) {
    obs$top <- tv
  }
  ns <- length(out$slice_n)
  structure(
    list(
      obs = obs,
      nodes = nodes,
      node_slices = data.frame(
        slice = out$st_slice + 1L,
        node = newid[out$st_node + 1L],
        n = out$st_n
      ),
      slices = data.frame(
        slice = seq_len(ns),
        from = as.Date(
          t0 + (seq_len(ns) - 1) * slice_days,
          origin = "1970-01-01"
        ),
        n = out$slice_n,
        nodes = out$slice_nodes
      ),
      heldout = if (length(held)) {
        data.frame(
          obs = ids[held],
          ahead = out$ahead[held],
          within = out$within[held]
        )
      } else {
        NULL
      },
      split_merge = if (split_merge > 0) {
        data.frame(
          move = c("split down", "merge up"),
          tried = out$sm_tried,
          taken = out$sm_taken
        )
      },
      params = list(
        carry = carry,
        half_life = half_life,
        slice_days = slice_days,
        gamma = gamma,
        lambda = lambda,
        stop = stop,
        stop_strength = stop_strength,
        stop_carry = stop_carry,
        base = base,
        beta = beta,
        max_depth = max_depth,
        label_weight = label_weight,
        label_beta = label_beta,
        min_label = min_label,
        min_mass = min_mass,
        sweeps = sweeps,
        split_merge = split_merge,
        anchored = !is.null(top),
        seed = seed,
        rng = rng,
        levels_used = levels_used,
        vocabulary = out$V,
        delta = out$delta
      )
    ),
    class = "lineage_ncrp"
  )
}

#' @export
print.lineage_ncrp <- function(x, ...) {
  o <- x$obs[!is.na(x$obs$node), ]
  cat(sprintf(
    "Temporal nested CRP: %d observations in %d slices, %d nodes, depth up to %d\n",
    nrow(o),
    nrow(x$slices),
    nrow(x$nodes),
    max(c(0, x$nodes$depth))
  ))
  by_depth <- table(factor(o$depth, levels = seq_len(max(c(1, o$depth)))))
  cat(
    "  observations by depth:",
    paste(
      sprintf("%s:%d", names(by_depth), as.integer(by_depth)),
      collapse = "  "
    ),
    "\n"
  )
  cat(
    "  nodes by depth:       ",
    paste(
      sprintf(
        "%s:%d",
        names(table(x$nodes$depth)),
        as.integer(table(x$nodes$depth))
      ),
      collapse = "  "
    ),
    "\n"
  )
  if (!is.null(x$split_merge)) {
    cat(
      "  split down",
      x$split_merge$taken[1],
      "of",
      x$split_merge$tried[1],
      "| merge up",
      x$split_merge$taken[2],
      "of",
      x$split_merge$tried[2],
      "\n"
    )
  }
  invisible(x)
}

#' Cut a fitted tree at a depth
#'
#' Gives each observation the node it passes through at `depth` (or its own
#' node, if it stops higher up), as a flat partition. The result has an `obs`
#' table with a `lineage` column, so [adjusted_rand()] and the other summaries
#' of a partition work on it.
#'
#' @param fit A `lineage_ncrp` fit.
#' @param depth The depth to cut at.
#' @return `fit` with `obs$lineage` set to the path prefix at `depth`, as an
#'   integer id, and `obs$cut` the prefix itself.
#' @examples
#' sim <- simulate_tree(weeks = 16, per_week = 100, seed = 2)
#' fit <- lineage_ncrp(sim$data, setNames(sim$info$date, sim$info$obs),
#'                     split_merge = 10, sweeps = 15, seed = 1)
#' table(ncrp_cut(fit, 1)$obs$cut)
#' table(ncrp_cut(fit, 2)$obs$cut)
#' @export
ncrp_cut <- function(fit, depth) {
  stopifnot(inherits(fit, "lineage_ncrp"))
  p <- fit$obs$path
  s <- strsplit(ifelse(is.na(p), "", p), ".", fixed = TRUE)
  cutp <- vapply(
    s,
    function(v) paste(v[seq_len(min(depth, length(v)))], collapse = "."),
    ""
  )
  cutp[is.na(p)] <- NA
  fit$obs$cut <- cutp
  fit$obs$lineage <- match(cutp, unique(cutp[!is.na(cutp)]))
  fit
}

#' Split names into paths
#'
#' Turns dotted names such as Pango lineages (`"BA.2.12.1"`), MeSH tree numbers
#' or patent classes into paths of levels. With `alias`, the first level is
#' expanded first, repeatedly, so that with the Pango alias key `"BA.2.12.1"`
#' becomes `B > 1 > 1 > 529 > 2 > 12 > 1`. A level is named by its whole prefix
#' when the model counts it, so two `"1"`s at the same depth under different
#' parents are different names.
#'
#' @param x Character vector of names. `NA` and `""` give an empty path.
#' @param sep Separator of the levels.
#' @param alias Optional named character vector (or list): the expansion of each
#'   first level. Entries that are empty or not a single string (recombinants in
#'   the Pango key) are not expanded.
#' @return A list of character vectors.
#' @examples
#' parse_paths(c("A.1.2", "A.1", "B.3", NA))
#' # Expand the first level with an alias key, as for Pango lineage names.
#' parse_paths(c("BA.2.12.1", "B.1.1.7"), alias = c(BA = "B.1.1.529"))
#' @export
parse_paths <- function(x, sep = ".", alias = NULL) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  if (!is.null(alias)) {
    ok <- vapply(
      alias,
      function(v) is.character(v) && length(v) == 1 && nzchar(v),
      TRUE
    )
    al <- unlist(alias[ok])
    done <- rep(FALSE, length(x))
    for (iter in 1:20) {
      head <- sub(paste0("\\", sep, ".*$"), "", x)
      a <- al[head]
      hit <- !done & !is.na(a) & nzchar(x)
      if (!any(hit)) {
        break
      }
      rest <- substring(x[hit], nchar(head[hit]) + 1L)
      x[hit] <- paste0(a[hit], rest)
      # An alias whose expansion starts with itself (X -> X.9) is expanded once,
      # not on every pass.
      done[hit] <- sub(paste0("\\", sep, ".*$"), "", x[hit]) == head[hit]
    }
  }
  lapply(strsplit(x, sep, fixed = TRUE), function(v) v[nzchar(v)])
}

#' Simulate lineages that form a tree
#'
#' Made-up weekly observations from a tree of lineages that branch, grow and die
#' out, each child holding its parent's items and a few of its own, as mutations
#' accumulate in a virus. For testing [lineage_ncrp()] against a known tree.
#'
#' @param weeks Number of weeks.
#' @param per_week Observations per week.
#' @param roots Top-level lineages at the start.
#' @param branch Chance per week that a live lineage opens a child.
#' @param new_items Items a child adds to its parent's.
#' @param core Items of each top-level lineage.
#' @param keep Chance that an observation shows each item of its lineage.
#' @param noise Items an observation picks up at random.
#' @param life Mean weeks a lineage stays active.
#' @param max_depth Deepest level.
#' @param seed Seed.
#' @return A list: `data` (obs, item, count), `info` (obs, date, node, path,
#'   depth), `tree` (node, parent, depth, born, dies).
#' @examples
#' sim <- simulate_tree(weeks = 10, per_week = 40, seed = 1)
#' head(sim$data)
#' head(sim$info)
#' sim$tree
#' @export
simulate_tree <- function(
  weeks = 30,
  per_week = 150,
  roots = 3,
  branch = 0.12,
  new_items = 6,
  core = 30,
  keep = 0.95,
  noise = 2,
  life = 14,
  max_depth = 6,
  seed = 1
) {
  set.seed(seed)
  nxt <- 0L
  item <- function(k) {
    ids <- nxt + seq_len(k)
    nxt <<- nxt + k
    paste0("m", ids)
  }
  tree <- data.frame(
    node = integer(0),
    parent = integer(0),
    depth = integer(0),
    born = integer(0),
    dies = integer(0)
  )
  items <- list()
  path <- character(0)
  open_node <- function(parent, born) {
    id <- nrow(tree) + 1L
    d <- if (parent == 0) 1L else tree$depth[parent] + 1L
    tree[id, ] <<- c(id, parent, d, born, born + max(3L, stats::rpois(1, life)))
    items[[id]] <<- c(
      if (parent > 0) items[[parent]],
      item(if (parent == 0) core else new_items)
    )
    path[id] <<- if (parent == 0) {
      as.character(id)
    } else {
      paste0(path[parent], ".", id)
    }
    id
  }
  for (r in seq_len(roots)) {
    open_node(0L, 0L)
  }
  rows <- list()
  info <- list()
  o <- 0L
  start <- as.Date("2021-01-04")
  for (w in 0:(weeks - 1)) {
    live <- which(tree$born <= w & tree$dies > w)
    for (u in live) {
      if (tree$depth[u] < max_depth && stats::runif(1) < branch) open_node(u, w)
    }
    live <- which(tree$born <= w & tree$dies > w)
    if (!length(live)) {
      open_node(0L, w)
      live <- nrow(tree)
    }
    age <- w - tree$born[live]
    wt <- pmin(1, (age + 1) / 3) * exp(-pmax(0, age - 2) / 10)
    pick <- live[sample.int(length(live), per_week, replace = TRUE, prob = wt)]
    for (u in pick) {
      o <- o + 1L
      it <- items[[u]][stats::runif(length(items[[u]])) < keep]
      it <- unique(c(it, paste0("n", sample.int(5000, noise))))
      id <- sprintf("s%06d", o)
      rows[[o]] <- data.frame(obs = id, item = it, count = 1)
      info[[o]] <- data.frame(
        obs = id,
        date = start + 7 * w + sample.int(7, 1) - 1,
        node = u,
        path = path[u],
        depth = tree$depth[u]
      )
    }
  }
  list(data = do.call(rbind, rows), info = do.call(rbind, info), tree = tree)
}
