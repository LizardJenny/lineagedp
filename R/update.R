#' Add new observations to a fit
#'
#' Continues a fit of [lineage_fit()] with observations dated after the slices
#' it covers, such as the next week of decklists or a new wave of a survey,
#' without refitting the earlier slices. The fit keeps the state its sampler
#' ended in (the lineages still open, their carried item and label counts, and
#' the random number generator), and `lineage_update()` starts the sampler again
#' from there, with the fit's settings.
#'
#' @section Same as one fit of everything:
#' With forward smoothing (`smoothing = "forward"`, the default of
#' [lineage_fit()]), no slice of a fit depends on later data, and the fit keeps
#' the state its sampler ended in exactly. So a fit continued with
#' `lineage_update()` is, bit for bit, the fit of all the observations at once
#' with the same settings and seed: the same lineages, slice tables, held-out
#' scores, merges, splits and state, whether or not the new observations bring
#' new items or new labels, and however many updates it takes. A fit with
#' `restarts` keeps every run, and the update continues each one and keeps the
#' best over all the slices, as one fit with restarts does.
#'
#' The update draws from the fit's own random number generator (`rng` of
#' [lineage_fit()]); a fit made before that choice existed goes on with
#' mulberry32.
#'
#' Fits with `smoothing = "all"` (the paper's model, which smooths every slice
#' over all the data's items and labels) cannot be continued: later data changes
#' their earlier slices. New observations must be dated after the fit's last
#' slice; to add observations to slices already fitted, refit with all the data.
#'
#' The new observations' slices are fitted with the fit's settings (`carry`,
#' `alpha`, `sweeps`, `split_merge`, `merge` and so on). New flux dates,
#' per-slice flux priors and card pools for the new slices can be given here;
#' the earlier ones still hold.
#'
#' @param fit A fit from [lineage_fit()] with forward smoothing (or from
#'   `lineage_update()`). Fits made before `lineage_update()` was added, and
#'   baselines from [lineage_baseline()], keep no state and cannot be continued.
#' @param data The new observations, in the same long form as for
#'   [lineage_fit()], with ids not used in `fit`.
#' @param date,label,holdout As for [lineage_fit()], for the new observations.
#' @param obs_weights Weights of the new observations, as for [lineage_fit()];
#'   needed if `fit` had them. They are rescaled within each new slice, as in
#'   one fit of everything, so the update is still that fit bit for bit. Given
#'   only here, the fit's earlier observations count 1 each.
#' @param flux_dates More dates of sudden change, added to the fit's.
#' @param flux_prior More per-slice flux priors (with `flux_detect`), added to
#'   the fit's.
#' @param flux_pool More rows of the card pool (with `flux_detect` and a pool),
#'   added to the fit's.
#' @param verbose Print a line after each new slice.
#'
#' @return A `lineage_fit` with the earlier observations and slices followed by
#'   the new ones (in the order they were added; one fit of everything lists
#'   observations in the data's order). Lineage ids go on from the fit's. With
#'   `merge = TRUE`, a merge in the new slices renames the merged lineage in
#'   earlier slices too, as it does in one fit. `params$updates` gives the last
#'   slice after each update.
#'
#' @seealso [predict.lineage_fit()] to place new observations in the fit's
#'   lineages without fitting them.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 30, seed = 1)
#' early <- sim$info$date < as.Date(sim$info$date[1]) + 56
#' old <- sim$data[sim$data$obs %in% sim$info$obs[early], ]
#' new <- sim$data[sim$data$obs %in% sim$info$obs[!early], ]
#'
#' fit <- lineage_fit(
#'   old,
#'   date = setNames(sim$info$date, sim$info$obs),
#'   origin = sim$info$date[1]
#' )
#' fit <- lineage_update(fit, new, date = setNames(sim$info$date, sim$info$obs))
#' lineages(fit)
#' @export
lineage_update <- function(
  fit,
  data,
  date,
  label = NULL,
  holdout = NULL,
  flux_dates = NULL,
  flux_prior = NULL,
  flux_pool = NULL,
  verbose = FALSE,
  obs_weights = NULL
) {
  if (!inherits(fit, "lineage_fit")) {
    stop("`fit` must be a fit from lineage_fit()", call. = FALSE)
  }
  if (is.null(fit$state)) {
    stop(
      "`fit` keeps no state to continue from: only fits from lineage_fit() ",
      "made since lineage_update() was ",
      "added can be updated (not baselines). Refit with lineage_fit().",
      call. = FALSE
    )
  }
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame", call. = FALSE)
  }
  if (!"obs" %in% names(data)) {
    stop("`data` needs the columns obs, item, count", call. = FALSE)
  }
  again <- intersect(unique(as.character(data$obs)), fit$obs$obs)
  if (length(again)) {
    stop(
      "observation ",
      again[1],
      " is already in `fit`: `data` must hold only new observations",
      call. = FALSE
    )
  }
  if (!identical(fit$params$smoothing, "forward")) {
    stop(
      "lineage_update() needs a fit with smoothing = \"forward\" (the ",
      "default): with \"all\", later data ",
      "changes the earlier slices, so the fit cannot be continued. Refit with ",
      "all the data.",
      call. = FALSE
    )
  }
  if (!is.null(fit$runs)) {
    # A fit with restarts: continue every run and keep the best over all the
    # slices, as one fit would.
    runs <- lapply(fit$runs, function(f) {
      f$runs <- NULL
      lineage_update(
        f,
        data,
        date,
        label = label,
        holdout = holdout,
        flux_dates = flux_dates,
        flux_prior = flux_prior,
        flux_pool = flux_pool,
        verbose = verbose,
        obs_weights = obs_weights
      )
    })
    return(pick_restart(
      runs,
      fit$restarts$seed,
      fit$params$seed,
      fit$params$restarts
    ))
  }
  args <- fit$state$model_args
  # Fits made before dormant_half_life (0.4.1 and earlier) kept the full carry
  # for silent lineages: continue them that way.
  if (!"dormant_half_life" %in% names(args)) {
    args$dormant_half_life <- Inf
  }
  # Fits made before the choice of generator (0.4.1 and earlier) used
  # mulberry32, and their state is that generator's.
  if (!"rng" %in% names(args)) {
    args$rng <- "mulberry32"
  }
  # Fits made before revival (0.4.1 and earlier) have it off.
  if (!"revive" %in% names(args)) {
    args$revive <- 0
    args$revive_days <- 84
  }
  # Fits made with the first form of revival (15 Dec 2026) kept every pooled
  # lineage for ever, pooled on weighted counts, at the full carry and with no
  # label memory: continue them as close to that as the sampler allows.
  if (!"revive_max_days" %in% names(args)) {
    args$revive_max_days <- Inf
    args$revive_min_obs <- 5
    args$revive_label_weight <- 0
    if (isTRUE(args$revive > 0)) {
      warning(
        "`fit` was made with an earlier form of revival: continued with ",
        "`revive_max_days = Inf`, `revive_min_obs = 5` and ",
        "`revive_label_weight = 0`, with its pooled lineages at the full ",
        "carry and counting weighted observations. Refit to use the ",
        "current revival.",
        call. = FALSE
      )
    }
  }
  if (length(flux_dates)) {
    added <- tryCatch(as.Date(flux_dates), error = function(e) NA)
    if (anyNA(added)) {
      stop(
        "`flux_dates` must be dates or \"YYYY-MM-DD\" strings",
        call. = FALSE
      )
    }
    args$flux_dates <- c(
      if (length(args$flux_dates)) as.Date(args$flux_dates),
      added
    )
  }
  if (!is.null(flux_prior)) {
    if (is.null(names(flux_prior))) {
      stop("`flux_prior` must be named by slice start date", call. = FALSE)
    }
    old <- args$flux_prior
    if (!is.null(old)) {
      old <- old[
        !as.character(as.Date(names(old))) %in%
          as.character(as.Date(names(flux_prior)))
      ]
    }
    args$flux_prior <- c(old, flux_prior)
  }
  if (!is.null(flux_pool)) {
    args$flux_pool <- rbind(args$flux_pool, flux_pool)
  }
  do.call(
    fit_temporal,
    c(
      list(
        data = data,
        date = date,
        label = label,
        obs_weights = obs_weights,
        holdout = holdout,
        verbose = verbose,
        previous = fit
      ),
      args
    )
  )
}

#' Place new observations in a fit's lineages
#'
#' Scores new observations against the lineages a fit ended with, without
#' fitting them or changing the fit: for each one, the probability of each
#' lineage still open and of a new lineage, given the state the fit's sampler
#' ended in. This is the "ahead" score of held-out observations in
#' [lineage_fit()], for observations that come after the fit. To fit new
#' observations and carry the lineages on, use [lineage_update()].
#'
#' An observation dated `g` slices after the fit's last one sees each lineage's
#' carried size decayed by `g` more slices (lineages that fall below `min_mass`
#' are closed), and the carried item mixes rescaled to `carry` (`flux_carry` in
#' a flux window of the fit's `flux_dates`). Each observation is scored on its
#' own: new observations do not see each other, though with forward smoothing an
#' item one of them brings counts as seen from its slice on. With `carry_items =
#' "asked"`, the items asked in a slice are those of the new observations in it.
#' Labels, if given, are scored with the flat label prior over the fit's labels
#' (the label accuracy prior, if the fit has one, is not used); labels the fit
#' does not use are ignored.
#'
#' @param object A fit from [lineage_fit()] or [lineage_update()].
#' @param newdata New observations, in the same long form as for
#'   [lineage_fit()].
#' @param date Their dates, on or after the first day after the fit's last
#'   slice.
#' @param label Optional labels, as for [lineage_fit()] (one per observation).
#'   Not yet for fits with `label_accuracy` or with several labels per
#'   observation (`label` a list), which stop with an error: leave it out to
#'   place the observations by their items alone.
#' @param type `"lineage"` for one row per observation, or `"prob"` for a matrix
#'   of probabilities with one row per observation and one column per open
#'   lineage, then `new`.
#' @param ... Not used.
#'
#' @return With `type = "lineage"`, a data frame with `obs`, `date`, `slice`,
#'   `lineage` (the most probable lineage, `NA` if a new lineage is more
#'   probable than any), `prob` (its probability), `new` (the probability of a
#'   new lineage) and `log_pred` (the observation's log predictive probability,
#'   its items only, as `ahead` in [lineage_fit()]).
#'
#' @examples
#' sim <- simulate_lineages(weeks = 10, obs_per_week = 30, seed = 1)
#' dates <- setNames(sim$info$date, sim$info$obs)
#' early <- dates < as.Date(dates[1]) + 56
#' fit <- lineage_fit(
#'   sim$data[sim$data$obs %in% names(dates)[early], ],
#'   dates,
#'   origin = dates[1]
#' )
#' new <- sim$data[sim$data$obs %in% names(dates)[!early], ]
#' head(predict(fit, new, dates))
#' @export
predict.lineage_fit <- function(
  object,
  newdata,
  date,
  label = NULL,
  type = c("lineage", "prob"),
  ...
) {
  type <- match.arg(type)
  fit <- object
  st <- fit$state
  if (is.null(st)) {
    stop("`object` keeps no state: refit with lineage_fit()", call. = FALSE)
  }
  if (
    !is.data.frame(newdata) ||
      !all(c("obs", "item", "count") %in% names(newdata))
  ) {
    stop(
      "`newdata` must be a data frame with the columns obs, item and count",
      call. = FALSE
    )
  }
  a <- st$model_args
  p <- fit$params
  if (isTRUE(p$revive > 0)) {
    stop(
      "predict() does not cover fits with `revive` yet: ",
      "use lineage_update() to continue the fit",
      call. = FALSE
    )
  }
  # The label term below is the flat prior's, for one name per observation:
  # with the label-accuracy prior or bags of names it would not be the fit's,
  # so such fits are scored on their items only (without `label`).
  if (!is.null(label)) {
    if (!is.null(p$label_accuracy)) {
      stop(
        "predict() does not cover `label` for fits with `label_accuracy` ",
        "yet: leave `label` out to place the observations by their items",
        call. = FALSE
      )
    }
    if (isTRUE(p$label_bags) || is.list(label)) {
      stop(
        "predict() does not cover several labels per observation yet: ",
        "leave `label` out to place the observations by their items",
        call. = FALSE
      )
    }
  }
  ids <- unique(as.character(newdata$obs))
  dates <- tryCatch(as.Date(per_obs(date, ids, "date")), error = function(e) {
    stop("`date` must be dates or \"YYYY-MM-DD\" strings", call. = FALSE)
  })
  if (anyNA(dates)) {
    stop("every observation needs a date", call. = FALSE)
  }
  sm <- st$sampler
  slice <- floor((as.numeric(dates) - st$t0) / p$slice_days)
  if (any(slice < sm$start)) {
    stop(
      "`date` must be on or after ",
      format(as.Date(st$t0 + sm$start * p$slice_days, origin = "1970-01-01")),
      ", the first day after the fit's last slice",
      call. = FALSE
    )
  }

  # Tokens as the sampler numbers them: the fit's vocabulary, then new ones.
  x <- row_weights(newdata, p$item_weights, p$part_weights)
  token <- paste(row_parts(newdata), as.character(newdata$item), sep = "\r")
  keep <- x > 0
  vocab <- unique(c(sm$vocab, token[keep]))
  V <- length(vocab)
  b <- p$beta
  row_i <- match(as.character(newdata$obs), ids)[keep]
  row_v <- match(token[keep], vocab)
  # The smoothing's token count: with "forward", the fit's tokens and the new
  # ones seen by each slice (in the observations given); with "all", every
  # token.
  forward <- identical(p$smoothing, "forward")
  new_first <- rep(-Inf, V)
  if (V > length(sm$vocab)) {
    fresh <- (length(sm$vocab) + 1):V
    new_first[fresh] <- vapply(
      fresh,
      function(v) min(slice[row_i[row_v == v]]),
      0
    )
  }
  Vb_at <- function(t) b * if (forward) sum(new_first <= t) else V
  # Each observation's tokens and weighted counts (an item on two rows is
  # summed, as in the sampler).
  obs_tok <- lapply(seq_along(ids), function(i) integer(0))
  obs_val <- lapply(seq_along(ids), function(i) numeric(0))
  if (any(keep)) {
    tok_by <- split(row_v, factor(row_i, levels = seq_along(ids)))
    val_by <- split(x[keep], factor(row_i, levels = seq_along(ids)))
    for (i in seq_along(ids)) {
      v <- unique(tok_by[[i]])
      obs_tok[[i]] <- v
      obs_val[[i]] <- vapply(
        v,
        function(u) sum(val_by[[i]][tok_by[[i]] == u]),
        0
      )
    }
  }

  n_open <- length(sm$open)
  # Carried token counts of the open clusters, as a matrix (clusters x tokens).
  carried <- matrix(0, n_open, V)
  for (q in seq_len(n_open)) {
    e <- seq.int(
      sm$tok_ptr[q] + 1,
      length.out = sm$tok_ptr[q + 1] - sm$tok_ptr[q]
    )
    carried[q, sm$tok_idx[e] + 1] <- sm$tok_val[e]
  }
  L <- length(p$labels_used)
  lab <- if (is.null(label)) {
    rep(NA_integer_, length(ids))
  } else {
    match(as.character(per_obs(label, ids, "label")), p$labels_used)
  }
  carried_lab <- matrix(0, n_open, max(L, 1))
  for (q in seq_len(n_open)) {
    e <- seq.int(
      sm$lab_ptr[q] + 1,
      length.out = sm$lab_ptr[q + 1] - sm$lab_ptr[q]
    )
    carried_lab[q, sm$lab_idx[e] + 1] <- sm$lab_val[e]
  }

  # Lineage numbers of the open clusters, after the fit's merges and those
  # pending at its end.
  lin <- match(sm$open, st$first_seen)
  mg <- rbind(fit$merges, st$pending_merges)
  if (!is.null(mg) && nrow(mg)) {
    alias <- seq_len(max(c(lin, mg$into, mg$merged)))
    for (m in seq_len(nrow(mg))) {
      alias[alias == mg$merged[m]] <- mg$into[m]
    }
    lin <- alias[lin]
  }

  flux_day <- if (length(a$flux_dates)) {
    as.numeric(as.Date(a$flux_dates))
  } else {
    numeric(0)
  }
  in_flux <- function(t) {
    s <- st$t0 + t * p$slice_days
    any(s >= flux_day - (p$slice_days - 1) & s < flux_day + p$flux_days)
  }
  asked <- identical(a$carry_items, "asked")
  seen <- rep(FALSE, V)
  seen[sm$seen_tok + 1] <- TRUE

  probs <- matrix(
    NA_real_,
    length(ids),
    n_open + 1,
    dimnames = list(ids, c(lin, "new"))
  )
  log_pred <- numeric(length(ids))
  for (t in sort(unique(slice))) {
    in_t <- which(slice == t)
    mass <- sm$mass * p$delta^(t - sm$start)
    open <- mass >= p$min_mass
    strength <- if (p$flux_detect == 0 && in_flux(t)) p$flux_carry else p$carry
    # A lineage silent for s slices brings carry x 0.5^(s slice_days /
    # dormant_half_life), as in the sampler; one per open cluster.
    dhl <- if (is.null(p$dormant_half_life)) Inf else p$dormant_half_life
    if (is.finite(dhl)) {
      silent <- sm$silent + (t - sm$start)
      strength <- strength *
        ifelse(silent > 0, 0.5^(silent * p$slice_days / dhl), 1)
    } else {
      strength <- rep(strength, n_open)
    }
    # The prior each open cluster brings into slice t (its `tot`), rescaled as
    # the sampler does.
    tot <- carried * 0
    for (q in which(open)) {
      ct <- sm$carry_total[q]
      if (!(ct > 0)) {
        next
      }
      tot[q, ] <- strength[q] / ct * carried[q, ]
    }
    if (asked) {
      mix <- numeric(V)
      for (i in in_t) {
        mix[obs_tok[[i]]] <- mix[obs_tok[[i]]] + obs_val[[i]]
      }
      mix_all <- sum(mix)
      mix_new <- sum(mix[!seen])
      if (mix_all > 0) {
        for (q in which(open)) {
          cp <- sum(carried[q, mix > 0 & seen])
          w_new <- if (cp > 0) mix_new / mix_all else 1
          tq <- numeric(V)
          if (cp > 0) {
            tq[mix > 0 & seen] <- strength[q] *
              (1 - w_new) *
              carried[q, mix > 0 & seen] /
              cp
          }
          fill <- mix > 0 & (!seen | cp == 0)
          tq[fill] <- strength[q] * mix[fill] / mix_all
          tot[q, ] <- tq
        }
      }
    }
    lik_total <- ifelse(sm$carry_total > 0, strength, 0)
    Vb <- Vb_at(t)
    for (i in in_t) {
      vi <- obs_tok[[i]]
      xi <- obs_val[[i]]
      X <- sum(xi)
      s <- rep(-Inf, n_open + 1)
      for (q in which(open)) {
        tv <- tot[q, vi] + b
        s[q] <- log(mass[q]) +
          lgamma(lik_total[q] + Vb) -
          lgamma(lik_total[q] + X + Vb) +
          sum(lgamma(tv + xi) - lgamma(tv))
      }
      s[n_open + 1] <- log(p$alpha) +
        lgamma(Vb) -
        lgamma(X + Vb) +
        sum(lgamma(b + xi) - lgamma(b))
      W <- p$alpha + sum(mass[open])
      log_pred[i] <- log_sum_exp(s) - log(W)
      if (!is.na(lab[i]) && p$label_weight > 0 && L > 0) {
        lp <- log(
          (carried_lab[, lab[i]] + p$label_beta) /
            (sm$carry_lab_total + L * p$label_beta)
        )
        s[seq_len(n_open)] <- s[seq_len(n_open)] + p$label_weight * lp
        s[n_open + 1] <- s[n_open + 1] + p$label_weight * log(1 / L)
      }
      probs[i, ] <- exp(s - log_sum_exp(s))
    }
  }
  if (type == "prob") {
    return(probs)
  }
  best <- if (ncol(probs) > 1) {
    max.col(probs, ties.method = "first")
  } else {
    rep(1L, nrow(probs))
  }
  is_new <- best == ncol(probs)
  data.frame(
    obs = ids,
    date = dates,
    slice = as.integer(slice) + 1L,
    lineage = ifelse(is_new, NA_integer_, c(lin, NA_integer_)[best]),
    prob = probs[cbind(seq_along(ids), best)],
    new = probs[, ncol(probs)],
    log_pred = log_pred,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

log_sum_exp <- function(v) {
  m <- max(v)
  if (!is.finite(m)) {
    return(m)
  }
  m + log(sum(exp(v - m)))
}
