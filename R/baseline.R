#' Baseline models to compare lineage_fit() with
#'
#' Fits one of three simpler models to the same data as [lineage_fit()], with
#' the same sampler, so that the comparison isolates what the temporal model
#' adds. The result is a `lineage_fit` (with the extra class
#' `lineage_baseline`), so [lineages()], [lineage_shares()], [label_accuracy()],
#' [adjusted_rand()] and [lineage_tune()] all take it as they take a fit of the
#' main model.
#'
#' @section Methods:
#' * `"rcrp"`: the plain recurrent Chinese restaurant process (Ahmed and Xing
#'   2008). Each cluster's item counts from earlier slices are carried into the
#'   next slice decayed by the half-life, as in [lineage_fit()], but they are
#'   not rescaled to a fixed total (`carry`): the carried counts themselves are
#'   the prior, so the memory of a lineage fades with its mass. This is
#'   [lineage_fit()] with `carry = 0` and the decayed counts carried (the
#'   JavaScript's `tight: 0, rho: 1`). With `label`, names are used as in
#'   [lineage_fit()] (the RCRP with names), and `group_start` sets whether
#'   observations are placed in groups of one name (the name-grouped start) or
#'   one at a time.
#' * `"static"`: one Dirichlet process mixture fitted to all the observations at
#'   once, with no time. The lineages are its clusters. It is the same sampler
#'   run on a single slice that holds everything.
#' * `"weekly"`: the mixture fitted to each slice on its own, with no memory,
#'   and its clusters linked slice to slice afterwards. Clusters of `min_size`
#'   or more observations are matched to the lineages seen in the last `memory`
#'   slices by the Hungarian algorithm on the Hellinger distance between their
#'   item mixes (each observation's weighted copies as shares, averaged over the
#'   cluster's observations); a match is accepted if the distance is at most
#'   `link_threshold`, and a cluster left unmatched opens a new lineage. A
#'   lineage is matched at the mix it had when last seen. Observations in
#'   smaller clusters are rogue: each is a lineage of its own. This is the
#'   weekly DP with Hungarian linking of Paper 1.
#'
#' The static and weekly methods here use the package's sampler (fixed `alpha`,
#' untempered copies by default), not the earlier JavaScript static clustering
#' (Escobar-West resampling of `alpha`, copies tempered by 0.25), so their
#' lineages are close to, not the same as, those of the paper's scripts. To
#' temper, scale `count` in `data`, or tune `evidence` with [lineage_tune()].
#'
#' For all three, `slice_days` and `origin` set the slices the lineages are
#' reported in (and, for `"weekly"`, the slices fitted), so [lineage_shares()]
#' reads the same way as for [lineage_fit()].
#'
#' @inheritParams lineage_fit
#' @param method `"rcrp"`, `"static"` or `"weekly"`; see the Methods section.
#' @param half_life Half-life of the carried counts, in days (`"rcrp"` only).
#' @param holdout Optional observations to leave out and score, as for
#'   [lineage_fit()]. For `"static"` and `"weekly"` only the `within` score
#'   means anything: there is no earlier slice to forecast from.
#' @param smoothing As for [lineage_fit()] (`"rcrp"` only).
#' @param revive,revive_days,revive_max_days,revive_min_obs,revive_label_weight
#'   Revival of quiet lineages, as for [lineage_fit()] (`"rcrp"` only; `revive
#'   = 0`, the default, is off). A pooled lineage keeps the decayed counts it
#'   had when it went into the pool, which are what the plain recurrent CRP
#'   carries.
#' @param link_threshold,memory,min_size For `"weekly"`: the largest Hellinger
#'   distance accepted as a link (0 to 1), how many slices back a lineage can
#'   still be matched, and the smallest cluster linked.
#'
#' @return A `lineage_fit` with the extra class `lineage_baseline`.
#'   `params$method` is the method. For `"weekly"` it also has `links`, one row
#'   per linked cluster: `slice`, `cluster` (its id in that slice's fit), `n`,
#'   `lineage` and `distance` (to the lineage it joined, `NA` if it opened one);
#'   and `clusters` has `carried` `NA`. For `"static"`, `clusters` gives each
#'   lineage's observations per slice.
#'
#' @seealso [lineage_fit()] for the main model; [lineage_tune()] with `model =
#'   "baseline"` to tune a baseline.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' rcrp <- lineage_baseline(
#'   sim$data,
#'   sim$info$date,
#'   method = "rcrp",
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' weekly <- lineage_baseline(sim$data, sim$info$date, method = "weekly")
#' static <- lineage_baseline(sim$data, sim$info$date, method = "static")
#' sapply(list(rcrp = rcrp, weekly = weekly, static = static), function(f) {
#'   adjusted_rand(f$obs$lineage, sim$info$lineage)
#' })
#'
#' # Tuned blind, by agreement between seeds:
#' tuned <- lineage_tune(
#'   sim$data,
#'   sim$info$date,
#'   model = "baseline",
#'   method = "weekly",
#'   n = 4
#' )
#' tuned$recommended
#' @export
lineage_baseline <- function(
  data,
  date,
  label = NULL,
  method = c("rcrp", "static", "weekly"),
  item_weights = NULL,
  part_weights = NULL,
  half_life = 7,
  slice_days = 7,
  origin = NULL,
  alpha = 3,
  beta = 0.03,
  label_weight = 1,
  label_beta = 0.5,
  min_label = 5,
  group_start = TRUE,
  min_mass = 0.05,
  revive = 0,
  revive_days = 84,
  revive_max_days = 8 * revive_days,
  revive_min_obs = 5,
  revive_label_weight = 0.5,
  sweeps = 30,
  seed = 1,
  holdout = NULL,
  link_threshold = 0.39,
  memory = 8,
  min_size = 5,
  smoothing = c("forward", "all"),
  rng = c("mersenne-twister", "mulberry32")
) {
  method <- match.arg(method)
  rng <- match.arg(rng)
  smoothing <- match.arg(smoothing)
  stopifnot(is.data.frame(data))
  if (!all(c("obs", "item", "count") %in% names(data))) {
    stop("`data` needs the columns obs, item and count", call. = FALSE)
  }
  if (
    !(is.numeric(link_threshold) &&
      length(link_threshold) == 1 &&
      is.finite(link_threshold) &&
      link_threshold >= 0 &&
      link_threshold <= 1)
  ) {
    stop("`link_threshold` must be one number from 0 to 1", call. = FALSE)
  }
  for (arg in c("memory", "min_size")) {
    value <- get(arg)
    if (
      !(is.numeric(value) &&
        length(value) == 1 &&
        is.finite(value) &&
        value >= 1 &&
        value == floor(value))
    ) {
      stop("`", arg, "` must be one whole number of 1 or more", call. = FALSE)
    }
  }
  common <- list(
    label = label,
    item_weights = item_weights,
    part_weights = part_weights,
    half_life = half_life,
    alpha = alpha,
    beta = beta,
    label_weight = label_weight,
    label_beta = label_beta,
    min_label = min_label,
    group_start = group_start,
    min_mass = min_mass,
    sweeps = sweeps,
    seed = seed,
    rng = rng,
    holdout = holdout,
    # a baseline cannot be continued (as_baseline() drops the state), so the
    # sampler does not build it
    keep_state = FALSE
  )

  check_revival_settings(
    revive,
    revive_days,
    revive_max_days,
    revive_min_obs,
    revive_label_weight
  )
  if (method != "rcrp" && revive != 0) {
    stop("`revive` is for method = \"rcrp\" only", call. = FALSE)
  }
  if (method == "rcrp") {
    fit <- do.call(
      fit_temporal,
      c(
        list(
          data = data,
          date = date,
          carry = 0,
          flux_carry = 0,
          rho = 1,
          revive = revive,
          revive_days = revive_days,
          revive_max_days = revive_max_days,
          revive_min_obs = revive_min_obs,
          revive_label_weight = revive_label_weight,
          slice_days = slice_days,
          origin = origin,
          smoothing = smoothing
        ),
        common
      )
    )
    return(as_baseline(fit, method, list()))
  }

  # Static and weekly: the slices the lineages are reported in, as lineage_fit()
  # would cut them.
  ids <- unique(as.character(data$obs))
  if (length(ids) == 0) {
    stop("`data` has no rows", call. = FALSE)
  }
  if (
    !(is.numeric(slice_days) &&
      length(slice_days) == 1 &&
      is.finite(slice_days) &&
      slice_days > 0)
  ) {
    stop("`slice_days` must be one positive number", call. = FALSE)
  }
  dates <- tryCatch(as.Date(per_obs(date, ids, "date")), error = function(e) {
    stop("`date` must be dates or \"YYYY-MM-DD\" strings", call. = FALSE)
  })
  if (anyNA(dates)) {
    stop("every observation needs a date", call. = FALSE)
  }
  t0 <- min(as.numeric(dates))
  if (!is.null(origin)) {
    origin_day <- if (length(origin) == 1) {
      as.numeric(tryCatch(as.Date(origin), error = function(e) NA))
    } else {
      NA
    }
    if (is.na(origin_day)) {
      stop("`origin` must be one date or \"YYYY-MM-DD\" string", call. = FALSE)
    }
    t0 <- origin_day + floor((t0 - origin_day) / slice_days) * slice_days
  }
  slice <- floor((as.numeric(dates) - t0) / slice_days) + 1L
  names(dates) <- ids
  names(slice) <- ids

  # Every observation in one slice: span the data, whatever slice_days is.
  # `rows`: the data rows of the observations `keep` (as row numbers or
  # TRUE/FALSE); `at`: their positions in `ids` (default: by name).
  label_all <- if (is.null(label)) {
    NULL
  } else {
    stats::setNames(per_obs(label, ids, "label"), ids)
  }
  holdout_all <- if (is.null(holdout)) {
    NULL
  } else {
    stats::setNames(per_obs(holdout, ids, "holdout"), ids)
  }
  one_slice <- function(rows, keep, at = keep) {
    span <- diff(range(as.numeric(dates[at]))) + 1
    args <- c(
      list(
        data = data[rows, , drop = FALSE],
        date = dates[at],
        slice_days = span,
        origin = NULL
      ),
      common
    )
    args$label <- if (is.null(label)) NULL else label_all[at]
    args$holdout <- if (is.null(holdout)) NULL else holdout_all[at]
    do.call(fit_temporal, args)
  }

  if (method == "static") {
    fit <- one_slice(rep(TRUE, nrow(data)), ids)
    fit <- reslice(fit, slice, t0, slice_days)
    return(as_baseline(fit, method, list()))
  }

  # ---- Weekly: one fit per slice, then link ---------------------------------
  # Each slice's data rows and observations, found once (rows keep their order
  # in `data`).
  row_obs <- match(as.character(data$obs), ids)
  rows_by_slice <- split(seq_len(nrow(data)), slice[row_obs])
  fits <- lapply(sort(unique(slice)), function(s) {
    at <- which(slice == s)
    list(
      slice = s,
      fit = one_slice(rows_by_slice[[as.character(s)]], ids[at], at)
    )
  })
  mix <- obs_mixes(data, ids, item_weights, part_weights)
  linked <- link_slices(fits, mix, link_threshold, memory, min_size)

  # Lineages numbered 1, 2, ... in the order they first appear (by slice, then
  # by the observations' order).
  raw <- stats::setNames(rep(NA_integer_, length(ids)), ids)
  raw[names(linked$z)] <- linked$z
  first_seen <- unique(raw[order(slice, seq_along(ids))])
  lineage <- stats::setNames(match(raw, first_seen[!is.na(first_seen)]), ids)
  links <- linked$links
  links$lineage <- lineage[links$first]
  links$first <- NULL

  labs <- if (is.null(label)) {
    NA_character_
  } else {
    trimws(as.character(per_obs(label, ids, "label")))
  }
  obs_table <- data.frame(
    obs = ids,
    date = unname(dates),
    label = labs,
    slice = as.integer(slice),
    lineage = unname(lineage),
    stringsAsFactors = FALSE
  )
  heldout <- do.call(rbind, lapply(fits, function(f) f$fit$heldout))
  params <- fits[[1]]$fit$params
  params$slice_days <- slice_days
  params$origin <- origin
  params$link_threshold <- link_threshold
  params$memory <- memory
  params$min_size <- min_size
  fit <- structure(
    list(
      obs = obs_table,
      slices = NULL,
      clusters = NULL,
      heldout = heldout,
      merges = NULL,
      split_merge = NULL,
      params = params
    ),
    class = "lineage_fit"
  )
  fit <- reslice(fit, slice, t0, slice_days)
  as_baseline(fit, method, list(links = links))
}

as_baseline <- function(fit, method, extra) {
  fit$params$method <- method
  fit$state <- NULL # lineage_update() continues lineage_fit() fits only
  # A static or weekly fit is cut into slices after the fact, so its sampler's
  # closures are not lineage deaths (lineage_events() then dates deaths by the
  # last slice seen). The RCRP's are.
  if (method != "rcrp") {
    fit$closed <- NULL
  }
  if (method == "rcrp") {
    fit$params[c("carry", "flux_carry")] <- list(0, 0)
  }
  for (k in names(extra)) {
    fit[[k]] <- extra[[k]]
  }
  class(fit) <- c("lineage_baseline", "lineage_fit")
  fit
}

# Report a fit in slices of slice_days from t0 (static and weekly fits are cut
# differently from how they are reported). `slice` is each observation's slice,
# named by observation.
reslice <- function(fit, slice, t0, slice_days) {
  fit$obs$slice <- as.integer(slice[fit$obs$obs])
  n_slices <- max(fit$obs$slice)
  fit$slices <- data.frame(
    slice = seq_len(n_slices),
    from = as.Date(t0, origin = "1970-01-01") +
      (seq_len(n_slices) - 1) * slice_days,
    n = tabulate(fit$obs$slice[!is.na(fit$obs$lineage)], n_slices),
    flux = FALSE
  )
  fitted <- fit$obs[!is.na(fit$obs$lineage), ]
  tab <- stats::aggregate(
    list(n = rep(1L, nrow(fitted))),
    list(slice = fitted$slice, lineage = fitted$lineage),
    length
  )
  tab <- tab[order(tab$slice, tab$lineage), ]
  tab$carried <- NA_real_
  rownames(tab) <- NULL
  fit$clusters <- tab
  fit$params$slice_days <- slice_days
  fit
}

# Each observation's item mix: its weighted copies per (part, item) as shares.
# The sums, their order (tokens sorted as sort() sorts them) and the division
# are those of tapply(x, token, sum) per observation, done in C++
# (src/weekly.cpp) for all observations at once. Returns the mixes packed (see
# weekly_obs_mixes_cpp()), with `ids`, the observations they are numbered by.
obs_mixes <- function(data, ids, item_weights, part_weights) {
  x <- row_weights(
    data,
    check_weights(item_weights, "item_weights"),
    check_weights(part_weights, "part_weights")
  )
  token <- paste(row_parts(data), as.character(data$item), sep = "\r")
  # ranks, in the collation sort() uses
  token <- match(token, sort(unique(token)))
  obs <- match(as.character(data$obs), ids)
  o <- order(obs, token) # ties keep the data's order
  mix <- weekly_obs_mixes_cpp(obs[o], token[o], x[o], length(ids))
  mix$ids <- ids
  mix
}

# Link the slices' clusters. `fits`: list of list(slice, fit); `mix`: from
# obs_mixes(). Returns z (lineage per observation, named; rogue observations get
# one of their own) and the links table (with `first`, an observation of each
# cluster).
link_slices <- function(fits, mix, threshold, memory, min_size) {
  ids <- mix$ids
  z <- rep(NA_integer_, length(ids))
  lin_centre <- list()
  lin_slice <- integer(0)
  next_rogue <- -1L
  link_slice <- link_cluster <- link_n <- link_first <- integer(0)
  link_distance <- numeric(0)
  for (f in fits) {
    o <- f$fit$obs[!is.na(f$fit$obs$lineage), ]
    members <- split(match(o$obs, ids), o$lineage)
    sizes <- lengths(members)
    big <- members[sizes >= min_size]
    for (m in members[sizes < min_size]) {
      z[m] <- seq(next_rogue, by = -1L, length.out = length(m))
      next_rogue <- next_rogue - length(m)
    }
    if (length(big) == 0) {
      next
    }
    centres <- weekly_centres_cpp(unname(big), mix$start, mix$tok, mix$val)
    cand <- which(f$slice - lin_slice <= memory)
    cost <- weekly_costs_cpp(centres, lin_centre[cand])
    match_to <- hungarian(cost)
    for (i in seq_along(big)) {
      d <- if (match_to[i] > 0) cost[i, match_to[i]] else NA_real_
      if (!is.na(d) && d <= threshold) {
        id <- cand[match_to[i]]
      } else {
        id <- length(lin_slice) + 1L
        d <- NA_real_
      }
      lin_centre[[id]] <- centres[[i]]
      lin_slice[id] <- f$slice
      z[big[[i]]] <- id
      k <- length(link_n) + 1L
      link_slice[k] <- as.integer(f$slice)
      link_cluster[k] <- as.integer(names(big)[i])
      link_n[k] <- length(big[[i]])
      link_distance[k] <- d
      link_first[k] <- big[[i]][1]
    }
  }
  links <- data.frame(
    slice = link_slice,
    cluster = link_cluster,
    n = link_n,
    distance = link_distance,
    first = ids[link_first],
    stringsAsFactors = FALSE
  )
  names(z) <- ids
  list(z = z[!is.na(z)], links = links)
}

# Hungarian algorithm (Kuhn-Munkres) on a rectangular cost matrix: for each row,
# the column it is assigned (0 if none: more rows than columns). In C++
# (src/weekly.cpp); hungarian_r() is the R it ports.
hungarian <- function(cost) {
  storage.mode(cost) <- "double"
  weekly_hungarian_cpp(cost)
}

# The R version of the weekly's bookkeeping, as it was before the C++ port: kept
# as the reference the tests check the C++ against.
obs_mixes_r <- function(data, ids, item_weights, part_weights) {
  x <- row_weights(
    data,
    check_weights(item_weights, "item_weights"),
    check_weights(part_weights, "part_weights")
  )
  token <- paste(row_parts(data), as.character(data$item), sep = "\r")
  by_obs <- split(
    data.frame(token = token, x = x, stringsAsFactors = FALSE),
    factor(as.character(data$obs), levels = ids)
  )
  lapply(by_obs, function(d) {
    s <- tapply(d$x, d$token, sum)
    s <- s[s > 0]
    if (length(s) == 0) {
      return(numeric(0))
    }
    s / sum(s)
  })
}

mix_centre_r <- function(mixes) {
  mixes <- Filter(length, mixes)
  if (length(mixes) == 0) {
    return(numeric(0))
  }
  all <- unlist(unname(mixes))
  s <- tapply(all, names(all), sum)
  s / sum(s)
}

mix_distance_r <- function(p, q) {
  if (length(p) == 0 || length(q) == 0) {
    return(1)
  }
  shared <- intersect(names(p), names(q))
  bc <- sum(sqrt(p[shared] * q[shared]))
  sqrt(max(0, 1 - min(1, bc)))
}

# The R Hungarian algorithm the C++ ports: a port of the JavaScript's
# (sim/methods.mjs).
hungarian_r <- function(cost) {
  n <- nrow(cost)
  m <- ncol(cost)
  if (n == 0 || m == 0) {
    return(integer(n))
  }
  N <- max(n, m)
  a <- matrix(1e9 / 2, N, N)
  a[seq_len(n), seq_len(m)] <- cost
  u <- numeric(N + 1)
  v <- numeric(N + 1)
  # p[j + 1]: row assigned to column j (0: none); column 0 is the dummy
  p <- integer(N + 1)
  way <- integer(N + 1)
  for (i in seq_len(N)) {
    p[1] <- i
    j0 <- 0L
    minv <- rep(Inf, N + 1)
    used <- logical(N + 1)
    repeat {
      used[j0 + 1] <- TRUE
      i0 <- p[j0 + 1]
      d <- Inf
      j1 <- 0L
      for (j in seq_len(N)) {
        if (!used[j + 1]) {
          cur <- a[i0, j] - u[i0 + 1] - v[j + 1]
          if (cur < minv[j + 1]) {
            minv[j + 1] <- cur
            way[j + 1] <- j0
          }
          if (minv[j + 1] < d) {
            d <- minv[j + 1]
            j1 <- j
          }
        }
      }
      for (j in 0:N) {
        if (used[j + 1]) {
          u[p[j + 1] + 1] <- u[p[j + 1] + 1] + d
          v[j + 1] <- v[j + 1] - d
        } else {
          minv[j + 1] <- minv[j + 1] - d
        }
      }
      j0 <- j1
      if (p[j0 + 1] == 0) break
    }
    repeat {
      j1 <- way[j0 + 1]
      p[j0 + 1] <- p[j1 + 1]
      j0 <- j1
      if (j0 == 0) break
    }
  }
  out <- integer(n)
  for (j in seq_len(m)) {
    if (p[j + 1] >= 1 && p[j + 1] <= n) out[p[j + 1]] <- j
  }
  out
}
