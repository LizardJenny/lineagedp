# tune_compare(): lineage_fit() and the baselines tuned the same way, so that a
# comparison between them is not a comparison between a tuned and an untuned
# method.

#' Tune lineage_fit() and the baselines the same way, and compare them
#'
#' Runs [lineage_tune()] once for each method in `methods`, with the same
#' search budget, the same seeds, the same held-out observations and halves,
#' and the same criteria, then sets the recommended configuration of each
#' method side by side, seed by seed. Comparing a tuned [lineage_fit()] with
#' baselines at their default settings credits the model with what tuning
#' found; this gives every method the same tuning.
#'
#' @section What is shared:
#' Every method is tuned with the same `search`, `n` (or `grid_points`),
#' `seeds` and `seed`, so the held-out observations, the halves and the seeds of
#' the sampler are the same for all of them. The criteria are fixed once for
#' all methods (by default `"heldout"` and `"stability"`, plus `"labels"` when
#' `truth` is given). Arguments in `...` are given to every method that takes
#' them, and dropped for those that do not (for example `carry` and
#' `dormant_half_life` for the baselines, and the revival settings (`revive`,
#' `revive_days`, `revive_max_days`, `revive_min_obs`, `revive_label_weight`)
#' for the static and weekly baselines); `args` adds arguments for one method
#' only. Each method searches its own default space ([tune_space()], with
#' `slice_days` from `...`), or the one given in `spaces`. With a grid search,
#' methods with fewer settings have fewer configurations; the `configs` column
#' of `best` says how many each had.
#'
#' @section Held-out scores:
#' A static or weekly baseline has no earlier slice to forecast from, so it can
#' only score held-out observations within their own slice. When any of
#' `methods` is `"static"` or `"weekly"`, `heldout_type` is `"within"` for
#' every method, so that the held-out scores of all of them measure the same
#' thing; with only `"fit"` and `"rcrp"` it is `"ahead"`. Asking for `"ahead"`
#' with a static or weekly baseline is an error.
#'
#' @section Reading the comparison:
#' `best` has the recommended configuration of each method and `current` its
#' default settings (configuration 0), so the gain from tuning each method can
#' be read next to the gap between methods. `paired` sets each method's
#' recommendation against that of `reference`, seed by seed: the seeds are the
#' same fits' seeds and the same held-out observations, so the differences are
#' paired. For `"stability"`, a seed's value is its mean agreement with the
#' other seeds, so its seeds are not independent. `results` pools every
#' configuration of every method, with the Pareto front and the mean percentile
#' rank (`score`) recomputed over the pool.
#'
#' @inheritParams lineage_tune
#' @param ... Arguments given to every method that takes them (for example
#'   `item_weights`, `slice_days` or `sweeps`), held fixed. A setting named
#'   here and in a method's space is tuned for that method, from this value.
#' @param methods The methods to tune: `"fit"` for [lineage_fit()], and
#'   `"rcrp"`, `"static"` and `"weekly"` for [lineage_baseline()].
#' @param spaces Optional named list of search spaces, one per method (names
#'   from `methods`), as `space` of [lineage_tune()]: a list of values and
#'   ranges, or a data frame of configurations to fit as given. A method not
#'   named searches its default space.
#' @param args Optional named list of argument lists, one per method, held
#'   fixed for that method only (for example `list(weekly = list(min_size =
#'   3))`).
#' @param heldout_type `NULL` (the default) picks `"ahead"` when every method
#'   can forecast and `"within"` otherwise; see the Held-out scores section.
#' @param reference The method the others are set against in `paired`.
#'
#' @return An object of class `lineage_tune_compare`, a list with:
#' \describe{
#'   \item{`best`}{One row per method: `method`, `config`, `settings` (the
#'     tuned settings as text), one column per criterion, `lineages`, `configs`
#'     (configurations that were fitted without error) and `seconds` (over all
#'     of the method's fits).}
#'   \item{`current`}{The same for each method's default settings.}
#'   \item{`paired`}{One row per method other than `reference`, criterion and
#'     seed: `method`, `criterion`, `seed`, `value`, `reference_value` and
#'     `difference` (`value - reference_value`, higher better for the method).}
#'   \item{`results`}{Every configuration of every method: `method`,
#'     `config`, `settings`, the criteria, `lineages`, `pareto`, `score` and
#'     `error`, with `pareto` and `score` over the pool.}
#'   \item{`tunes`}{The [lineage_tune()] run of each method, named by method.}
#'   \item{`dropped`}{For each method, the arguments in `...` it does not
#'     take.}
#'   \item{`criteria`, `heldout_type`, `reference`, `seeds`}{The settings of
#'     the comparison.}
#' }
#'
#' @seealso [lineage_tune()] for one method; [tune_space()] for the default
#'   spaces.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' cmp <- tune_compare(
#'   sim$data,
#'   sim$info$date,
#'   methods = c("fit", "rcrp"),
#'   n = 4,
#'   truth = sim$info$lineage
#' )
#' cmp
#' cmp$paired
#' @export
tune_compare <- function(
  data,
  date,
  label = NULL,
  ...,
  methods = c("fit", "rcrp", "static", "weekly"),
  spaces = NULL,
  args = NULL,
  search = c("random", "grid"),
  n = 30,
  grid_points = 3,
  criteria = NULL,
  truth = NULL,
  holdout = 0.2,
  heldout_type = NULL,
  seeds = 1:2,
  select = c("balanced", "first"),
  reference = methods[1],
  cores = 1,
  backend = c("auto", "future", "multicore", "cluster", "sequential"),
  seed = 1,
  verbose = FALSE
) {
  all_methods <- c("fit", "rcrp", "static", "weekly")
  stop_unless(
    is.character(methods) &&
      length(methods) >= 2 &&
      all(methods %in% all_methods) &&
      !anyDuplicated(methods),
    "`methods` must be two or more of ",
    paste0("\"", all_methods, "\"", collapse = ", "),
    ", each once"
  )
  stop_unless(
    is.character(reference) &&
      length(reference) == 1 &&
      reference %in% methods,
    "`reference` must be one of `methods`"
  )
  search <- match.arg(search)
  backend <- match.arg(backend)
  if (!is.function(select)) {
    select <- match.arg(select)
  }
  shared <- list(...)
  check_tune_dots(shared)
  stop_unless(
    !("method" %in% names(shared)),
    "give the baselines in `methods`, not `method` in `...`"
  )
  for (what in c("spaces", "args")) {
    value <- get(what)
    stop_unless(
      is.null(value) ||
        (is.list(value) &&
          !is.null(names(value)) &&
          all(names(value) %in% methods)),
      "`",
      what,
      "` must be a list named by methods in `methods`"
    )
  }

  # The same criteria and the same kind of held-out score for every method.
  if (is.null(criteria)) {
    criteria <- default_criteria("fit", truth, seeds)
  }
  no_forecast <- intersect(methods, c("static", "weekly"))
  if (is.null(heldout_type)) {
    heldout_type <- if (length(no_forecast) > 0) "within" else "ahead"
  }
  heldout_type <- match.arg(heldout_type, c("ahead", "within"))
  uses_heldout <- any(vapply(
    criteria,
    function(x) identical(x, "heldout"),
    logical(1)
  ))
  stop_unless(
    !(uses_heldout && heldout_type == "ahead" && length(no_forecast) > 0),
    "`heldout_type = \"ahead\"` can't score ",
    paste(no_forecast, collapse = " or "),
    ", which has no earlier slice to forecast from; use \"within\" for ",
    "every method"
  )

  # ---- One tuning run per method --------------------------------------------
  tunes <- list()
  dropped <- list()
  for (m in methods) {
    model <- if (m == "fit") "fit" else "baseline"
    target <- if (m == "fit") lineage_fit else lineage_baseline
    takes <- names(shared) %in% names(formals(target))
    # Revival is for the lineages and the "rcrp" baseline only: the static and
    # weekly baselines refuse `revive`, so it is dropped for them.
    if (m %in% c("static", "weekly")) {
      takes <- takes & !names(shared) %in% revival_settings
    }
    fixed <- shared[takes]
    dropped[[m]] <- as.character(names(shared)[!takes])
    if (!is.null(args[[m]])) {
      fixed <- utils::modifyList(fixed, args[[m]])
    }
    if (model == "baseline") {
      fixed$method <- m
    }
    if (verbose) {
      message("Tuning ", method_name(m))
    }
    tunes[[m]] <- do.call(
      lineage_tune,
      c(
        list(data = data, date = date, label = label),
        fixed,
        list(
          model = model,
          space = spaces[[m]],
          search = search,
          n = n,
          grid_points = grid_points,
          criteria = criteria,
          truth = truth,
          holdout = holdout,
          heldout_type = heldout_type,
          seeds = seeds,
          select = select,
          cores = cores,
          backend = backend,
          seed = seed,
          verbose = verbose
        )
      )
    )
  }
  crit <- names(tunes[[1]]$criteria)

  # ---- Each method's recommendation and current settings --------------------
  row_of <- function(m, which) {
    tu <- tunes[[m]]
    r <- tu$results
    k <- if (which == "best") tu$best else 1
    out <- data.frame(
      method = m,
      config = r$config[k],
      settings = settings_text(r[k, names(tu$space), drop = FALSE]),
      stringsAsFactors = FALSE
    )
    out <- cbind(out, r[k, c(crit, "lineages"), drop = FALSE])
    out$configs <- sum(is.na(r$error))
    out$seconds <- sum(r$seconds)
    rownames(out) <- NULL
    out
  }
  best <- do.call(rbind, lapply(methods, row_of, which = "best"))
  current <- do.call(rbind, lapply(methods, row_of, which = "current"))

  # ---- Paired, seed by seed, against the reference ---------------------------
  seed_values <- function(m) {
    tu <- tunes[[m]]
    b <- tu$by_seed
    b[b$config == tu$results$config[tu$best], , drop = FALSE]
  }
  ref <- seed_values(reference)
  paired <- do.call(
    rbind,
    lapply(setdiff(methods, reference), function(m) {
      mine <- seed_values(m)
      key <- paste(mine$criterion, mine$seed)
      ref_value <- ref$value[match(key, paste(ref$criterion, ref$seed))]
      data.frame(
        method = rep(m, nrow(mine)),
        criterion = mine$criterion,
        seed = mine$seed,
        value = mine$value,
        reference_value = ref_value,
        difference = mine$value - ref_value,
        stringsAsFactors = FALSE
      )
    })
  )
  rownames(paired) <- NULL

  # ---- Every configuration of every method, ranked over the pool ------------
  results <- do.call(
    rbind,
    lapply(methods, function(m) {
      r <- tunes[[m]]$results
      out <- data.frame(
        method = rep(m, nrow(r)),
        config = r$config,
        settings = settings_text(r[, names(tunes[[m]]$space), drop = FALSE]),
        stringsAsFactors = FALSE
      )
      out <- cbind(out, r[, c(crit, "lineages"), drop = FALSE])
      out$error <- r$error
      out
    })
  )
  rownames(results) <- NULL
  scores <- as.matrix(results[, crit, drop = FALSE])
  scores[!is.na(results$error), ] <- NA_real_
  results$pareto <- pareto_front(scores)
  results$score <- rank_score(scores)
  results <- results[, c(setdiff(names(results), "error"), "error")]

  structure(
    list(
      best = best,
      current = current,
      paired = paired,
      results = results,
      tunes = tunes,
      dropped = dropped,
      criteria = tunes[[1]]$criteria,
      heldout_type = heldout_type,
      reference = reference,
      seeds = seeds
    ),
    class = "lineage_tune_compare"
  )
}

#' @export
print.lineage_tune_compare <- function(x, ...) {
  crit <- names(x$criteria)
  cat(
    "Tuning ",
    length(x$tunes),
    " methods the same way: ",
    paste(names(x$tunes), collapse = ", "),
    "\n",
    sep = ""
  )
  cat(
    "  criteria: ",
    paste(crit, collapse = ", "),
    " (higher is better)",
    if ("heldout" %in% crit) paste0("; held-out scored ", x$heldout_type),
    "\n",
    "  ",
    length(x$seeds),
    " seed",
    if (length(x$seeds) > 1) "s",
    ", the same held-out observations for every method\n",
    sep = ""
  )
  show <- function(tab) {
    tab <- tab[, c("method", crit, "lineages", "configs"), drop = FALSE]
    print(format_table(tab), row.names = FALSE, right = TRUE)
  }
  cat("\nRecommended settings of each method:\n")
  show(x$best)
  cat("\nDefault settings of each method:\n")
  show(x$current)
  p <- x$paired[!is.na(x$paired$difference), , drop = FALSE]
  if (nrow(p) > 0) {
    key <- interaction(p$method, p$criterion, drop = TRUE, lex.order = TRUE)
    agg <- do.call(
      rbind,
      lapply(split(p, key), function(d) {
        data.frame(
          method = d$method[1],
          criterion = d$criterion[1],
          mean_difference = mean(d$difference),
          better = sum(d$difference > 0),
          worse = sum(d$difference < 0),
          stringsAsFactors = FALSE
        )
      })
    )
    cat(
      "\nEach recommendation minus that of ",
      x$reference,
      ", seed by seed:\n",
      sep = ""
    )
    print(format_table(agg), row.names = FALSE, right = TRUE)
  }
  invisible(x)
}

# ---- Helpers ----------------------------------------------------------------

method_name <- function(m) {
  if (m == "fit") {
    "lineage_fit()"
  } else {
    paste0("lineage_baseline(method = \"", m, "\")")
  }
}

# The tuned settings of each row as one string, such as "alpha=3, beta=0.03".
settings_text <- function(tab) {
  if (ncol(tab) == 0) {
    return(rep("", nrow(tab)))
  }
  parts <- lapply(names(tab), function(s) {
    v <- tab[[s]]
    shown <- if (is.numeric(v)) {
      vapply(v, function(z) format(signif(z, 3)), character(1))
    } else {
      as.character(v)
    }
    paste0(s, "=", shown)
  })
  do.call(paste, c(parts, sep = ", "))
}
