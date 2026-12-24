#' Tune the settings of a fit on your own data
#'
#' Fits a model at many settings and scores each fit by criteria that need no
#' ground truth, then recommends a configuration. It works for the lineages
#' ([lineage_fit()]) and for the variants inside them ([lineage_variants()]), on
#' any data the two functions take.
#'
#' @section Search:
#' `space` says which settings to move and over what values. Each entry is named
#' after an argument of the model (or one of the extra settings below) and is
#' either a vector of values to try or a [tune_range()]. With `search =
#' "random"` (the default), `n` configurations are drawn at random from the
#' whole space at once, so every setting moves together: a random joint search,
#' which covers a space of many settings far better than a grid of the same
#' size. A range is drawn uniformly (on the log scale if `log = TRUE`) and
#' rounded to two significant figures; a vector of values is drawn from evenly.
#' With `search = "grid"`, every combination is fitted, and a range contributes
#' `grid_points` evenly spaced values. The model's current settings (its
#' defaults, or the values given in `...`) are always fitted too, as
#' configuration 0, so each score can be read as a change from them.
#'
#' To choose the configurations yourself, give `space` as a data frame: one
#' column per setting, named as in a space, and one row per configuration.
#' Every row is fitted as given (with configuration 0 added, and a row equal to
#' it dropped), and `search`, `n` and `grid_points` are not used. This fits a
#' partial grid, settings that move together, or the best rows of an earlier
#' run, for example `space = head(tuned$results[order(-tuned$results$score),
#' c("carry", "beta")], 5)`.
#'
#' `space = NULL` uses [tune_space()]: for lineages, `alpha` from 1 to 10,
#' `carry` from 100 to 2000, `half_life` from half a slice to two slices (3.5
#' to 14 days on the default weekly slices) and `beta` from 0.01 to 0.1, all on
#' the log scale, plus `label_weight` from 0 to 2 when there are labels,
#' `flux_carry` from 100 to 500 when there are `flux_dates`, and
#' `dormant_half_life` from one slice to eight (7 to 56 days on weekly slices,
#' log scale) when dormant fading is turned on, that is when a finite
#' `dormant_half_life` is given in `...`; when it is not given (the fit then
#' uses its default) or is `Inf`, it is left out. When revival is turned on,
#' by giving `revive` above 0 in `...`, the space for `lineage_fit()` and the
#' `"rcrp"` baseline also has `revive` from 0 to 3, `revive_days` from two
#' slices to 52 (14 to 364 days on weekly slices, log scale), `revive_max_days`
#' from 8 slices to 416 (log scale), `revive_min_obs` from 2 to 20 (whole
#' numbers, log scale) and, when there are labels, `revive_label_weight` from 0
#' to 1. Time settings scale with `slice_days` from `...`, so the same
#' space suits weekly, monthly or quarterly slices. On weekly slices these are
#' the ranges of the sensitivity analysis of Paper 1. There, on
#' decklists, `alpha`, `label_weight` and the item and part weights barely
#' mattered; `carry`, `beta`, the half-life and the tempering mattered at the
#' ends of their ranges. For variants: `evidence` from 0.2 to 0.6, `alpha` from
#' 0.1 to 2, `carry` from 100 to 2000, `base` from 10 to 200 and `min_size` of
#' 3, 5, 8 or 10. `evidence`, the tempering of the variants pass, is the setting
#' that decides how readily a lineage is cut into variants.
#'
#' Three extra settings can be tuned for lineages. `item_weight` gives every
#' item named in `item_weights` that weight (for example the weight of lands),
#' `part_weight` does the same for `part_weights` (for example the weight of the
#' sideboard), and `evidence` multiplies every copy by a number, the tempering
#' of the fit (1 by default; Paper 1 found values below 1 cost lineages).
#'
#' @section Criteria:
#' Real data has no truth to score against, so the default criteria need none.
#' Each is computed for every seed in `seeds` and averaged, and on each one
#' higher is better.
#'
#' * `"heldout"`: the mean log predictive probability of a fixed share `holdout`
#'   of the observations, left out of every fit (the same ones for every
#'   configuration). By default each is scored before its own slice is fitted, a
#'   forecast one slice ahead (`heldout_type = "ahead"`). It rewards a model
#'   that remembers each lineage's exact item mix, so on its own it favours a
#'   strong carry, little smoothing and more, finer lineages. Log predictives
#'   are only comparable between fits that count copies the same way, so it
#'   cannot be used when `item_weight`, `part_weight` or `evidence` is tuned.
#'   Lineages only.
#' * `"stability"`: agreement between the fits at different seeds (adjusted Rand
#'   index between every pair of seeds, averaged). A sampler that settles in the
#'   same lineages from any seed has found structure in the data, not in one
#'   run. It rewards coarser fits, so it pulls the other way from `"heldout"`.
#'   For variants it is the agreement within each lineage that either fit
#'   splits, weighted by size, and `NA` for a configuration that splits nothing,
#'   since agreeing on no split says nothing.
#' * `"halves"`: agreement of a fit to a random half of each slice's
#'   observations with the fit to all of them, on the half (one half per seed).
#'   This is the half-sample check of Paper 1; it costs a second fit per seed.
#' * `"labels"`: agreement (adjusted Rand index) with `truth`, reference labels
#'   you trust, such as hand labels of a sample. Labels passed as `label` also
#'   steer the fit, so scoring against them is circular; use labels that were
#'   not given to the fit where you can.
#' * A function: any scoring function of your own, given in a named list such as
#'   `criteria = list("stability", spread = function(fit) ...)`. It is called
#'   with each fit (a `lineage_fit` or `lineage_variants`) and must return one
#'   number, higher better.
#'
#' The default is `c("heldout", "stability")` for lineages and `"stability"` for
#' variants, with `"labels"` added when `truth` is given. Every result also
#' reports `lineages`, the number of lineages with 5 or more observations (for
#' variants, `variants`: the variants of 5 or more in the lineages that are
#' split), as a check on what a criterion is rewarding.
#'
#' @section The recommendation:
#' With `select = "balanced"` (the default), the recommended configuration is
#' the one, among those not beaten on every criterion at once (the Pareto
#' front), with the best mean percentile rank over the criteria; ties go to the
#' one closest to the current settings. Because `"heldout"` and `"stability"`
#' pull in opposite directions, this picks a compromise rather than the extreme
#' either prefers. With `select = "first"` it is the best on the first
#' criterion, ties broken by the next. `select` can also be a function of the
#' results table that returns a row number. Read the recommendation as a
#' starting point: `summary()` shows which settings move the scores at all, and
#' where a setting is flat, the current value is as good as any.
#'
#' @section Baselines:
#' With `model = "baseline"`, the model is [lineage_baseline()], and its
#' `method` (`"rcrp"`, the default, `"static"` or `"weekly"`) is given in `...`
#' and held fixed: tune one method at a time, so that each is tuned the same way
#' as [lineage_fit()] and on the same criteria. The default spaces
#' ([tune_space()] with `model = "baseline"`) are `alpha` and `beta` over the
#' same ranges as for lineages, plus `half_life` for `"rcrp"` (in slices, as
#' for lineages), `link_threshold`
#' from 0.2 to 0.6 and `memory` of 1, 2, 4 or 8 slices for `"weekly"`, and
#' `label_weight` when there are labels; `evidence`, `item_weight` and
#' `part_weight` can be added. The criteria are as for lineages. A static or
#' weekly fit has no earlier slice to forecast from, so for them `"heldout"`
#' always scores the held-out observations within their slice (`heldout_type =
#' "within"`).
#'
#' @section Trees of unknown depth:
#' With `model = "ncrp"`, the model is [lineage_ncrp()], fitted to the data as
#' [lineage_fit()] is (with `date`, and with `label` as names that are paths).
#' The default space ([tune_space()] with `model = "ncrp"`) covers the tree
#' prior and the time settings together: `gamma` from 1 to 10 (how readily a new
#' top-level lineage opens), `lambda` from 0.2 to 2 (the factor on it for each
#' level down), `stop` from 0.2 to 0.8 and `stop_strength` from 0.3 to 10 (how
#' readily an observation stops at an inner node), `carry` from 100 to 2000,
#' `half_life` from half a slice to two slices, `base` from 10 to 500 (how strongly a new
#' child starts from its parent's mix) and `beta` from 0.01 to 0.1, on the log
#' scale except `stop`, plus `label_weight` from 0 to 2 when there are labels.
#' `item_weight`, `part_weight` and `evidence` can be added as for lineages, and
#' so can any other argument of [lineage_ncrp()] (for example `stop_carry`,
#' `split_merge` or `max_depth`).
#'
#' The criteria and their defaults are as for lineages. `"heldout"` is
#' [lineage_ncrp()]'s own held-out score: each held-out observation is walked
#' down the tree, over every path the tree prior allows, and scored by the log
#' predictive probability of its items (its name is not scored, so
#' `label_weight` can be tuned with it). It is the counterweight to
#' `"stability"`, which on its own rewards a tree that does not split.
#' `"stability"`, `"halves"` and `"labels"` compare trees as flat partitions: by
#' default the whole path of each observation, so two trees agree only where
#' they agree at every level; give `depth` to compare them cut at that depth
#' instead (with `depth = 1`, the top-level lineages only, which is what flat
#' reference labels such as hand labels of deck names describe). Besides
#' `lineages` (the top-level nodes holding 5 or more observations in their
#' subtrees), the results report `nodes`, the nodes at any depth that do.
#'
#' @section Parallel fits:
#' Every configuration and seed is a separate fit, and fits run in parallel.
#' With `backend = "auto"`, the fits go through \pkg{future.apply} when a
#' parallel `future::plan()` is set; otherwise `cores` above 1 uses forked
#' processes on Linux and macOS and a socket cluster on Windows. Each fit has
#' its own seed and the configurations are drawn before any fit, so the results
#' do not depend on the backend or the number of cores. Socket-cluster workers
#' do not see your global variables, so a scoring function there must carry what
#' it needs; the future backend finds globals itself.
#'
#' @param data A long data frame as for [lineage_fit()].
#' @param date,label The dates and optional labels of the observations, as for
#'   [lineage_fit()]. For variants, `date` can be left out when `fit` is a
#'   `lineage_fit`, and `label` is not used.
#' @param ... Other arguments of the model, held fixed across configurations
#'   (for example `item_weights`, `part_weights`, `flux_dates` or `sweeps`). A
#'   setting given here and also in `space` is tuned, and the value given here
#'   is the one configuration 0 uses.
#' @param model `"fit"` to tune [lineage_fit()], `"variants"` to tune
#'   [lineage_variants()] inside the lineages of `fit`, `"tree"` to tune
#'   [lineage_tree()] inside them, or `"baseline"` to tune [lineage_baseline()];
#'   give its `method` in `...` (see the Baselines section). For trees the
#'   default criteria are `"heldout"` (the held-out observations are placed in
#'   the tree and scored, see [lineage_tree()]; their lineage comes from `fit`)
#'   and `"stability"` (agreement of the trees' paths within each lineage, as
#'   for variants); the count column is `nodes`, the nodes below the lineages
#'   with 5 or more observations. `"ncrp"` tunes [lineage_ncrp()]; see the Trees
#'   of unknown depth section.
#' @param fit For `model = "variants"` or `"tree"`: the `lineage_fit` (or data
#'   frame with `obs` and `lineage`) whose lineages are split. It can also be a
#'   list of them, one per seed in `seeds`: seed `k` then splits fit `k`, and
#'   `"stability"` compares whole paths (lineage and builds) across the fits, so
#'   it also counts the noise that comes from refitting the lineages. With one
#'   fit, stability only compares the splits of that fit within each lineage,
#'   which can overstate how stable the builds are once the lineages are
#'   refitted with another seed.
#' @param depth For `model = "ncrp"`: the depth at which trees are cut before
#'   they are compared by `"stability"`, `"halves"` and `"labels"` (see
#'   [ncrp_cut()]). `NULL` (the default) or `Inf` compares whole paths.
#' @param space The settings to tune: a named list of value vectors and
#'   [tune_range()]s, or a data frame of configurations, one per row (see the
#'   Search section). `NULL` uses [tune_space()].
#' @param search `"random"` or `"grid"`; see the Search section.
#' @param n Random search: number of configurations drawn (besides configuration
#'   0).
#' @param grid_points Grid search: values taken from each [tune_range()].
#' @param criteria What to score each fit by: a character vector of `"heldout"`,
#'   `"stability"`, `"halves"` and `"labels"`, or a named list that can also
#'   hold functions. `NULL` picks the defaults (see the Criteria section).
#' @param truth Optional reference labels for the `"labels"` criterion, laid out
#'   like `date`. `NA` and `""` count as unknown.
#' @param holdout For `"heldout"`: the share of observations held out (drawn
#'   with `seed`), or a logical vector laid out like `date`.
#' @param heldout_type `"ahead"` (scored before the observation's slice is
#'   fitted) or `"within"`.
#' @param seeds Seeds of the sampler; every configuration is fitted with each.
#'   `"stability"` needs two or more. The sampler's random number generator,
#'   `rng`, can be given in `...`.
#' @param select How to pick the recommended configuration: `"balanced"`,
#'   `"first"` or a function; see the recommendation section.
#' @param cores Fits run at once; see the Parallel fits section.
#' @param backend `"auto"`, `"future"`, `"multicore"`, `"cluster"` or
#'   `"sequential"`.
#' @param seed Seed for drawing the configurations, the held-out observations
#'   and the halves. The global random number stream is left as it was.
#' @param verbose Report progress: a line saying how many fits will be run, then
#'   one line per fit that finishes, with the fits done out of the total, the
#'   time elapsed and a rough estimate of the time left (the time so far per fit
#'   done, times the fits left). With `backend = "multicore"` and `"sequential"`
#'   each fit is reported as it finishes. With `"cluster"` and `"future"` the
#'   fits are handed out in batches of one per worker and reported batch by
#'   batch, so a fast fit can wait on a slow one in its batch. Messages go
#'   through [message()], so [suppressMessages()] silences them. Progress never
#'   changes the results.
#'
#' @return An object of class `lineage_tune`, a list with:
#' \describe{
#'   \item{`results`}{One row per configuration: `config` (0 for the current
#'     settings), one column per tuned setting, one per criterion, `lineages`
#'     (or `variants` or `nodes`; for `"ncrp"` both `lineages` and `nodes`),
#'     `pareto` (on the Pareto front), `score` (the mean percentile rank used by
#'     `select = "balanced"`), `seconds` (summed over its fits) and `error` (the
#'     first error any of its fits gave, if one failed).}
#'   \item{`by_seed`}{One row per configuration, seed and criterion: `config`,
#'     `seed`, `criterion` and `value`, the criterion for that seed alone (for
#'     `"stability"`, the seed's mean agreement with the other seeds), so the
#'     spread between seeds shows how much of a difference between
#'     configurations is noise. Configurations that failed have no rows.}
#'   \item{`recommended`}{The arguments given in `...` with the recommended
#'     settings in place, a named list ready for [do.call()] with the model (see
#'     the examples).}
#'   \item{`best`}{The row of `results` recommended.}
#'   \item{`criteria`, `space`, `model`, `search`, `seeds`, `select`,
#'   `depth`}{The settings of the search. With a table of configurations,
#'   `space` holds the values of each column and `search` is `"table"`.}
#' }
#'
#' @seealso [tune_space()] and [tune_range()] to set up the search;
#'   [summary.lineage_tune()] and [plot.lineage_tune()] to read the results.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' tuned <- lineage_tune(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights,
#'   n = 6,
#'   seeds = 1:2
#' )
#' tuned
#' summary(tuned)
#'
#' # A grid over two settings, scored also against labels kept out of the fit:
#' tuned <- lineage_tune(
#'   sim$data,
#'   sim$info$date,
#'   space = list(
#'     carry = c(100, 500, 2000),
#'     beta = tune_range(0.01, 0.1, log = TRUE)
#'   ),
#'   search = "grid",
#'   truth = sim$info$lineage
#' )
#' tuned$recommended
#'
#' # Refit with the recommendation:
#' fit <- do.call(
#'   lineage_fit,
#'   c(list(sim$data, sim$info$date), tuned$recommended)
#' )
#' @export
lineage_tune <- function(
  data,
  date = NULL,
  label = NULL,
  ...,
  model = c("fit", "variants", "baseline", "tree", "ncrp"),
  fit = NULL,
  depth = NULL,
  space = NULL,
  search = c("random", "grid"),
  n = 30,
  grid_points = 3,
  criteria = NULL,
  truth = NULL,
  holdout = 0.2,
  heldout_type = c("ahead", "within"),
  seeds = 1:2,
  select = c("balanced", "first"),
  cores = 1,
  backend = c("auto", "future", "multicore", "cluster", "sequential"),
  seed = 1,
  verbose = FALSE
) {
  model <- match.arg(model)
  search <- match.arg(search)
  heldout_type <- match.arg(heldout_type)
  backend <- match.arg(backend)
  if (!is.function(select)) {
    select <- match.arg(select)
  }
  fixed <- list(...)
  check_tune_dots(fixed)
  stopifnot(
    is.data.frame(data),
    all(c("obs", "item", "count") %in% names(data))
  )
  ids <- unique(as.character(data$obs))
  check_tune_settings(seeds, n, cores, depth, model)

  # ---- The model and its fixed arguments ------------------------------------
  method <- NULL
  if (model == "baseline") {
    method <- if (is.null(fixed$method)) "rcrp" else fixed$method
    if (
      !(is.character(method) &&
        length(method) == 1 &&
        method %in% c("rcrp", "static", "weekly"))
    ) {
      stop("`method` must be \"rcrp\", \"static\" or \"weekly\"", call. = FALSE)
    }
    fixed$method <- method
  }
  split_model <- model %in% c("variants", "tree")
  across_fits <- FALSE
  if (!split_model) {
    target <- switch(
      model,
      fit = lineage_fit,
      baseline = lineage_baseline,
      ncrp = lineage_ncrp
    )
    if (is.null(date)) {
      stop("`date` is needed to fit lineages", call. = FALSE)
    }
    dates <- stats::setNames(as.Date(per_obs(date, ids, "date")), ids)
    labs <- if (is.null(label)) {
      NULL
    } else {
      stats::setNames(per_obs(label, ids, "label"), ids)
    }
  } else {
    target <- if (model == "tree") lineage_tree else lineage_variants
    if (is.null(fit)) {
      stop(
        "`model = \"",
        model,
        "\"` needs the `fit` whose lineages are split",
        call. = FALSE
      )
    }
    split_inputs <- tune_split_inputs(fit, seeds, ids, date)
    dates <- split_inputs$dates
    fit_dfs <- split_inputs$fits
    across_fits <- length(fit_dfs) > 1
    fit_for <- function(k) fit_dfs[[if (across_fits) k else 1]]
    labs <- NULL
  }

  # ---- The space and the criteria -------------------------------------------
  # A table of configurations is fitted row by row as given; its columns, as
  # vectors of the values they hold, are the space the checks, the summary and
  # the plots read.
  given <- NULL
  if (is.data.frame(space)) {
    given <- tune_table(space)
    space <- lapply(given, function(v) sort(unique(v)))
    search <- "table"
  }
  if (is.null(space)) {
    space <- tune_space(
      model,
      labels = !is.null(labs),
      flux = !is.null(fixed$flux_dates) || isTRUE(fixed$flux_detect > 0),
      method = method,
      slice_days = if (is.null(fixed$slice_days)) 7 else fixed$slice_days,
      dormant = model == "fit" && dormant_on(fixed),
      revival = revival_on(fixed) &&
        (model == "fit" || (model == "baseline" && identical(method[1], "rcrp")))
    )
  }
  if ("method" %in% names(space)) {
    stop("tune one baseline `method` at a time", call. = FALSE)
  }
  space <- check_space(space, target, model, fixed)
  if (length(space) == 0) {
    stop("`space` has no settings to tune", call. = FALSE)
  }

  if (is.null(criteria)) {
    criteria <- default_criteria(model, truth, seeds)
  }
  if (
    model == "baseline" &&
      method != "rcrp" &&
      "heldout" %in% criteria &&
      heldout_type == "ahead"
  ) {
    # A static or weekly fit has no earlier slice to forecast from: score
    # held-out observations within.
    heldout_type <- "within"
  }
  criteria <- check_criteria(criteria, model, seeds, truth, space)

  if (!is.null(truth)) {
    truth <- as.character(per_obs(truth, ids, "truth"))
    truth[!is.na(truth) & trimws(truth) == ""] <- NA
    names(truth) <- ids
  }

  # ---- Held-out observations and halves ------------------------------------
  # Drawn once, shared by every configuration.
  held <- NULL
  if ("heldout" %in% criteria) {
    held <- tune_holdout(holdout, ids, seed)
  }
  halves <- NULL
  if ("halves" %in% criteria) {
    slice_days <- if (is.null(fixed$slice_days)) 7 else fixed$slice_days
    halves <- tune_halves(ids, dates, held, seeds, seed, slice_days)
  }

  # ---- Configurations -------------------------------------------------------
  baseline <- baseline_config(space, target, fixed, model)
  configs <- if (!is.null(given)) {
    given
  } else if (search == "grid") {
    grid_configs(space, grid_points)
  } else {
    with_seed(seed, random_configs(space, n))
  }
  configs <- rbind(baseline, configs)
  configs <- configs[!duplicated(configs), , drop = FALSE]
  configs <- cbind(config = seq_len(nrow(configs)) - 1L, configs)
  rownames(configs) <- NULL

  # ---- One job per configuration, seed and role -----------------------------
  roles <- c("main", if ("halves" %in% criteria) "half")
  jobs <- expand.grid(
    role = roles,
    seed_index = seq_along(seeds),
    config = configs$config,
    stringsAsFactors = FALSE
  )
  jobs <- jobs[, c("config", "seed_index", "role")]
  if (verbose) {
    message(
      nrow(configs),
      " configurations x ",
      length(seeds),
      " seeds: ",
      nrow(jobs),
      " fits"
    )
  }

  custom <- Filter(is.function, criteria)
  heldout_wanted <- "heldout" %in% criteria
  min_size_report <- 5

  run_one <- function(j) {
    job <- jobs[j, ]
    config <- as.list(configs[
      configs$config == job$config,
      names(space),
      drop = FALSE
    ])
    s <- seeds[job$seed_index]
    started <- proc.time()[["elapsed"]]
    out <- tryCatch(
      {
        keep_ids <- if (job$role == "half") halves[[job$seed_index]] else ids
        main_job <- heldout_wanted && job$role == "main"
        if (!split_model) {
          args <- lineage_job_args(
            config,
            fixed,
            data,
            keep_ids,
            job$role == "half",
            dates,
            labs,
            if (main_job) stats::setNames(held, ids),
            s
          )
          if (model == "ncrp") {
            f <- do.call(lineage_ncrp, args)
            score_ncrp_job(f, depth, heldout_type, custom, min_size_report)
          } else {
            f <- do.call(target, args)
            score_lineage_job(f, heldout_type, custom, min_size_report)
          }
        } else {
          args <- split_job_args(
            config,
            fixed,
            data,
            keep_ids,
            fit_for(job$seed_index),
            if (!is.null(date)) dates,
            if (main_job && model == "tree") {
              stats::setNames(held, ids)[keep_ids]
            },
            s
          )
          if (model == "tree") {
            tr <- do.call(lineage_tree, args)
            score_tree_job(tr, custom, min_size_report)
          } else {
            v <- do.call(lineage_variants, args)
            score_variants_job(v, custom, min_size_report)
          }
        }
      },
      error = function(e) list(error = conditionMessage(e))
    )
    out$seconds <- proc.time()[["elapsed"]] - started
    out
  }

  progress <- if (verbose) {
    progress_reporter(nrow(jobs), "fits", function(j, out) {
      job <- jobs[j, ]
      paste0(
        "config ",
        job$config,
        ", seed ",
        seeds[job$seed_index],
        if (job$role == "half") ", half",
        if (is.list(out) && !is.null(out$error)) paste0(", failed: ", out$error)
      )
    })
  }
  fits <- run_jobs(seq_len(nrow(jobs)), run_one, cores, backend, progress)
  fits <- lapply(fits, function(x) {
    if (is.list(x) && !is.null(x$seconds)) {
      x
    } else {
      list(error = "the worker running this fit failed", seconds = 0)
    }
  })

  # ---- Score each configuration ---------------------------------------------
  crit_names <- names(criteria)
  scores <- matrix(
    NA_real_,
    nrow(configs),
    length(criteria),
    dimnames = list(NULL, crit_names)
  )
  n_lineages <- rep(NA_real_, nrow(configs))
  n_nodes <- rep(NA_real_, nrow(configs))
  seconds <- numeric(nrow(configs))
  errors <- rep(NA_character_, nrow(configs))

  # Each criterion per seed: what the means in `scores` average. Stability per
  # seed is the seed's mean agreement with every other seed, so its mean over
  # seeds is the stability score.
  by_seed <- list()
  for (r in seq_len(nrow(configs))) {
    mine <- which(jobs$config == configs$config[r])
    seconds[r] <- sum(vapply(fits[mine], function(x) x$seconds, numeric(1)))
    failed <- Filter(function(x) !is.null(x$error), fits[mine])
    if (length(failed) > 0) {
      errors[r] <- failed[[1]]$error
      next
    }
    main <- fits[mine[jobs$role[mine] == "main"]]
    half <- fits[mine[jobs$role[mine] == "half"]]
    n_lineages[r] <- mean(vapply(main, function(x) x$lineages, numeric(1)))
    if (model == "ncrp") {
      n_nodes[r] <- mean(vapply(main, function(x) x$nodes, numeric(1)))
    }

    for (k in seq_along(criteria)) {
      scored <- score_criterion(
        criteria[[k]],
        crit_names[k],
        main,
        half,
        truth,
        model,
        across_fits,
        split_model
      )
      per_seed <- scored$per_seed
      scores[r, k] <- scored$score
      by_seed[[length(by_seed) + 1]] <- data.frame(
        config = configs$config[r],
        seed = seeds,
        criterion = crit_names[k],
        value = per_seed,
        stringsAsFactors = FALSE
      )
    }
  }
  scores[is.nan(scores)] <- NA_real_
  if (all(!is.na(errors))) {
    stop("every fit failed; the first error was: ", errors[1], call. = FALSE)
  }
  if (any(!is.na(errors))) {
    warning(
      sum(!is.na(errors)),
      " of ",
      nrow(configs),
      " configurations failed; see `error` in the results",
      call. = FALSE
    )
  }

  results <- cbind(configs, as.data.frame(scores))
  results[[count_name(model)]] <- n_lineages
  if (model == "ncrp") {
    results$nodes <- n_nodes
  }
  results$pareto <- pareto_front(scores)
  results$score <- rank_score(scores)
  results$seconds <- seconds
  results$error <- errors
  by_seed <- if (length(by_seed) > 0) {
    do.call(rbind, by_seed)
  } else {
    data.frame(
      config = integer(),
      seed = numeric(),
      criterion = character(),
      value = numeric()
    )
  }
  by_seed$value[is.nan(by_seed$value)] <- NA_real_

  best <- pick_best(results, scores, select, space, configs[1, , drop = FALSE])
  recommended <- recommended_args(
    as.list(results[best, names(space), drop = FALSE]),
    fixed,
    model
  )

  structure(
    list(
      results = results,
      by_seed = by_seed,
      recommended = recommended,
      best = best,
      criteria = criteria,
      space = space,
      model = model,
      method = method,
      search = search,
      seeds = seeds,
      select = select,
      depth = depth,
      fixed = fixed
    ),
    class = "lineage_tune"
  )
}

# ---- Helpers of lineage_tune() ------------------------------------------------

# A table of configurations given as `space`: named columns, at least one row,
# no missing values; factors become text.
tune_table <- function(tab) {
  stop_unless(
    nrow(tab) >= 1 && ncol(tab) >= 1 && !anyDuplicated(names(tab)),
    "a table of configurations in `space` needs one or more rows and ",
    "columns with different names"
  )
  for (k in names(tab)) {
    if (is.factor(tab[[k]])) {
      tab[[k]] <- as.character(tab[[k]])
    }
    stop_unless(
      is.atomic(tab[[k]]) && !anyNA(tab[[k]]),
      "column `",
      k,
      "` of the table in `space` must be values with none missing"
    )
  }
  tab <- as.data.frame(as.list(tab), stringsAsFactors = FALSE)
  rownames(tab) <- NULL
  tab
}

# Whether dormant fading is turned on for the search: a finite
# `dormant_half_life` given in `...`. lineage_fit()'s own default does not
# count, so a run that does not name it searches the same space as before.
dormant_on <- function(fixed) {
  d <- fixed$dormant_half_life
  is.numeric(d) && length(d) == 1 && is.finite(d)
}

# Whether revival is turned on for the search: `revive` above 0 given in
# `...` (its value is configuration 0's). Without it the space is as before.
revival_on <- function(fixed) {
  r <- fixed$revive
  is.numeric(r) && length(r) == 1 && is.finite(r) && r > 0
}

# The settings of revival, which only lineage_fit() and the "rcrp" baseline
# take.
revival_settings <- c(
  "revive",
  "revive_days",
  "revive_max_days",
  "revive_min_obs",
  "revive_label_weight"
)

check_tune_dots <- function(fixed) {
  reserved <- c("data", "date", "label", "seed", "holdout", "fit", "cores")
  if (any(names(fixed) %in% reserved)) {
    stop(
      "pass ",
      paste(intersect(names(fixed), reserved), collapse = ", "),
      " as arguments of lineage_tune(), not in `...`",
      call. = FALSE
    )
  }
  stop_unless(
    !(length(fixed) > 0 && (is.null(names(fixed)) || any(names(fixed) == ""))),
    "arguments in `...` must be named"
  )
}

check_tune_settings <- function(seeds, n, cores, depth, model) {
  stop_unless(
    is.numeric(seeds) && length(seeds) >= 1 && !anyNA(seeds),
    "`seeds` must be numbers"
  )
  stop_unless(
    is.numeric(n) && length(n) == 1 && n >= 1,
    "`n` must be 1 or more"
  )
  stop_unless(
    is.numeric(cores) &&
      length(cores) == 1 &&
      cores >= 1 &&
      cores == floor(cores),
    "`cores` must be a whole number, 1 or more"
  )
  if (!is.null(depth)) {
    stop_unless(model == "ncrp", "`depth` is for `model = \"ncrp\"` only")
    stop_unless(
      is.numeric(depth) && length(depth) == 1 && !is.na(depth) && depth >= 1,
      "`depth` must be one number, 1 or more (Inf for whole paths)"
    )
  }
}

# The fits whose lineages a split model (variants or trees) splits: one fit
# for every seed, or a list of fits, one per seed (seed k splits fit k). Each
# comes back as a data frame of `obs`, `lineage` and `date`, with the dates
# (from `date`, else from the first fit, else NA).
tune_split_inputs <- function(fit, seeds, ids, date) {
  fits_in <- if (inherits(fit, "lineage_fit") || is.data.frame(fit)) {
    list(fit)
  } else {
    fit
  }
  stop_unless(
    is.list(fits_in) && length(fits_in) %in% c(1, length(seeds)),
    "`fit` must be one lineage_fit (or data frame), or a list of them ",
    "with one per seed"
  )
  known <- if (inherits(fits_in[[1]], "lineage_fit")) {
    fits_in[[1]]$obs
  } else {
    fits_in[[1]]
  }
  dates <- if (!is.null(date)) {
    as.Date(per_obs(date, ids, "date"))
  } else if ("date" %in% names(known)) {
    as.Date(known$date[match(ids, as.character(known$obs))])
  } else {
    rep(as.Date(NA), length(ids))
  }
  dates <- stats::setNames(dates, ids)
  fits <- lapply(fits_in, function(f) {
    lin <- lineage_table(f)
    data.frame(
      obs = ids,
      lineage = lin$lineage[match(ids, lin$obs)],
      date = dates,
      stringsAsFactors = FALSE
    )
  })
  list(dates = dates, fits = fits)
}

# Held-out score and stability by default (stability only for variants), plus
# agreement with `truth` if given; stability needs two seeds or more, and the
# halves are the fallback when nothing else is left.
default_criteria <- function(model, truth, seeds) {
  criteria <- if (model == "variants") {
    "stability"
  } else {
    c("heldout", "stability")
  }
  if (!is.null(truth)) {
    criteria <- c(criteria, "labels")
  }
  if (length(seeds) < 2) {
    criteria <- setdiff(criteria, "stability")
  }
  if (length(criteria) == 0) {
    criteria <- "halves"
  }
  criteria
}

# The held-out observations, drawn once and shared by every configuration:
# `holdout` as given (TRUE or FALSE per observation), or a random share.
tune_holdout <- function(holdout, ids, seed) {
  if (is.logical(holdout)) {
    held <- as.logical(per_obs(holdout, ids, "holdout"))
    stop_unless(
      !anyNA(held),
      "`holdout` must be TRUE or FALSE for every observation"
    )
  } else {
    stop_unless(
      is.numeric(holdout) &&
        length(holdout) == 1 &&
        holdout > 0 &&
        holdout < 1,
      "`holdout` must be a share between 0 and 1, or a logical vector"
    )
    held <- with_seed(
      seed,
      seq_along(ids) %in% sample.int(length(ids), round(holdout * length(ids)))
    )
  }
  stop_unless(any(held), "no observation is held out")
  held
}

# One random half of the observations not held out per seed, drawn within
# each slice (all observations are one stratum when a date is missing).
tune_halves <- function(ids, dates, held, seeds, seed, slice_days) {
  stratum <- if (anyNA(dates)) {
    rep(1, length(ids))
  } else {
    floor(as.numeric(dates - min(dates)) / slice_days)
  }
  pool <- if (is.null(held)) rep(TRUE, length(ids)) else !held
  lapply(seq_along(seeds), function(k) {
    with_seed(seed + k, {
      pick <- logical(length(ids))
      for (s in split(which(pool), stratum[pool])) {
        take <- if (length(s) == 1) {
          s[stats::runif(1) < 0.5]
        } else {
          sample(s, round(length(s) / 2))
        }
        pick[take] <- TRUE
      }
      ids[pick]
    })
  })
}

# Arguments of one lineage fit (lineage_fit(), lineage_baseline() or
# lineage_ncrp()) in a tuning run: the configuration on top of the fixed
# arguments, on all observations or on one half (`half`).
lineage_job_args <- function(
  config,
  fixed,
  data,
  keep_ids,
  half,
  dates,
  labs,
  holdout,
  seed
) {
  rows <- if (half) {
    as.character(data$obs) %in% keep_ids
  } else {
    rep(TRUE, nrow(data))
  }
  args <- fit_args(config, fixed, data[rows, , drop = FALSE])
  args$date <- dates[keep_ids]
  if (!is.null(labs)) {
    args$label <- labs[keep_ids]
  }
  if (!is.null(holdout)) {
    args$holdout <- holdout
  }
  args$seed <- seed
  args
}

# Arguments of one split (lineage_tree() or lineage_variants()) in a tuning
# run: the fit's lineages (`fit_df`) are split on the observations kept.
split_job_args <- function(
  config,
  fixed,
  data,
  keep_ids,
  fit_df,
  dates,
  holdout,
  seed
) {
  rows <- as.character(data$obs) %in% keep_ids
  args <- fit_args(config, fixed, data[rows, , drop = FALSE], tempering = FALSE)
  args$fit <- fit_df[fit_df$obs %in% keep_ids, , drop = FALSE]
  if (!is.null(dates)) {
    args$date <- dates[keep_ids]
  }
  if (!is.null(holdout)) {
    args$holdout <- holdout
  }
  args$seed <- seed
  args
}

# The scores of one fitted job: each custom criterion's value, and the mean
# held-out score if there is one.
custom_scores <- function(custom, fitted) {
  vapply(custom, function(g) as.numeric(g(fitted))[1], numeric(1))
}

mean_heldout <- function(heldout, type) {
  if (!is.null(heldout)) mean(heldout[[type]]) else NA_real_
}

score_lineage_job <- function(f, heldout_type, custom, min_size) {
  part <- stats::setNames(f$obs$lineage, f$obs$obs)
  sizes <- table(part)
  list(
    partition = part,
    heldout = mean_heldout(f$heldout, heldout_type),
    lineages = sum(sizes >= min_size),
    custom = custom_scores(custom, f)
  )
}

# An nCRP fit's partition is its paths cut at `depth` (whole paths without);
# lineages are the top-level nodes with min_size or more observations.
score_ncrp_job <- function(f, depth, heldout_type, custom, min_size) {
  placed <- !is.na(f$obs$path)
  cut <- if (is.null(depth) || is.infinite(depth)) {
    f$obs$path
  } else {
    ncrp_cut(f, depth)$obs$cut
  }
  sizes <- ncrp_subtree_sizes(f$obs$path[placed])
  list(
    partition = stats::setNames(cut, f$obs$obs)[placed],
    heldout = mean_heldout(f$heldout, heldout_type),
    lineages = sum(sizes >= min_size & !grepl(".", names(sizes), fixed = TRUE)),
    nodes = sum(sizes >= min_size),
    custom = custom_scores(custom, f)
  )
}

score_tree_job <- function(tr, custom, min_size) {
  fitted <- !tr$obs$held_out
  list(
    partition = stats::setNames(tr$obs$path, tr$obs$obs)[fitted],
    lineage = stats::setNames(tr$obs$lineage, tr$obs$obs)[fitted],
    heldout = if (!is.null(tr$heldout)) {
      mean(tr$heldout$score, na.rm = TRUE)
    } else {
      NA_real_
    },
    lineages = sum(tr$nodes$depth > 0 & tr$nodes$n >= min_size),
    custom = custom_scores(custom, tr)
  )
}

# Variants are scored as "lineage variant" pairs; lineages counts the
# variants with min_size or more observations in lineages that split.
score_variants_job <- function(v, custom, min_size) {
  part <- stats::setNames(
    ifelse(is.na(v$obs$lineage), NA, paste(v$obs$lineage, v$obs$variant)),
    v$obs$obs
  )
  split_lineages <- v$variants$lineage[v$variants$variant > 1]
  big <- v$variants[
    v$variants$lineage %in% split_lineages & v$variants$n >= min_size,
  ]
  list(
    partition = part,
    lineage = stats::setNames(v$obs$lineage, v$obs$obs),
    heldout = NA_real_,
    lineages = nrow(big),
    custom = custom_scores(custom, v)
  )
}

# One criterion of one configuration: its value per seed and its score (the
# mean over seeds). Stability per seed is the seed's mean agreement with every
# other seed.
score_criterion <- function(
  crit,
  crit_name,
  main,
  half,
  truth,
  model,
  across_fits,
  split_model
) {
  ari <- NULL
  per_seed <- if (is.function(crit)) {
    vapply(main, function(x) x$custom[[crit_name]], numeric(1))
  } else if (crit == "heldout") {
    vapply(main, function(x) x$heldout, numeric(1))
  } else if (crit == "labels") {
    vapply(
      main,
      function(x) adjusted_rand(x$partition, truth[names(x$partition)]),
      numeric(1)
    )
  } else if (crit == "stability") {
    pairs <- utils::combn(length(main), 2)
    ari <- apply(pairs, 2, function(p) {
      agreement(main[[p[1]]], main[[p[2]]], model, across_fits)
    })
    vapply(
      seq_along(main),
      function(k2) {
        mean(ari[pairs[1, ] == k2 | pairs[2, ] == k2], na.rm = split_model)
      },
      numeric(1)
    )
  } else if (crit == "halves") {
    vapply(
      seq_along(main),
      function(k2) agreement(main[[k2]], half[[k2]], model),
      numeric(1)
    )
  }
  score <- if (identical(crit, "stability")) {
    stability_score(ari, split_model)
  } else {
    mean(per_seed, na.rm = identical(crit, "halves") && split_model)
  }
  list(per_seed = per_seed, score = score)
}

#' Ranges and default search spaces for lineage_tune()
#'
#' `tune_range()` marks a setting to be drawn from a continuous range.
#' `tune_space()` gives the default space of [lineage_tune()], taken from the
#' sensitivity analysis of Paper 1; edit it to add or drop settings.
#'
#' @param lower,upper The ends of the range.
#' @param log Draw on the log scale (for settings that act multiplicatively,
#'   such as a carry strength).
#' @param integer Round draws to whole numbers.
#' @param model `"fit"` for [lineage_fit()], `"variants"` for
#'   [lineage_variants()], `"tree"` for [lineage_tree()], `"baseline"` for
#'   [lineage_baseline()] or `"ncrp"` for [lineage_ncrp()].
#' @param method For `model = "baseline"`: the baseline's method (see
#'   [lineage_tune()]).
#' @param labels Include `label_weight` (lineages and `"ncrp"` only; set it when
#'   the fit has labels).
#' @param flux Include `flux_carry` (lineages only; set it when the fit has
#'   `flux_dates`).
#' @param slice_days Length of a slice in days, as given to the model. The
#'   ranges of `half_life` and `dormant_half_life` are set in slices and given
#'   in days: `half_life` from `0.5 * slice_days` to `2 * slice_days`,
#'   `dormant_half_life` from `slice_days` to `8 * slice_days`.
#' @param dormant Include `dormant_half_life` (lineages only; set it when the
#'   fit is given a finite `dormant_half_life`).
#' @param revival Include the revival settings: `revive`, `revive_days`,
#'   `revive_max_days`, `revive_min_obs` and, with `labels`,
#'   `revive_label_weight` (lineages and the `"rcrp"` baseline; set it when the
#'   fit is given `revive` above 0).
#'
#' @return `tune_range()`: an object of class `tune_range`. `tune_space()`: a
#'   named list of them.
#'
#' @examples
#' tune_space()
#' tune_space(slice_days = 91, dormant = TRUE) # quarterly slices
#' space <- tune_space(labels = FALSE)
#' space$half_life <- NULL             # keep the half-life fixed
#' space$merge <- c(FALSE, TRUE)       # and try merges on and off
#' names(space)
#' @export
tune_range <- function(lower, upper, log = FALSE, integer = FALSE) {
  if (
    !(is.numeric(lower) &&
      is.numeric(upper) &&
      length(lower) == 1 &&
      length(upper) == 1 &&
      is.finite(lower) &&
      is.finite(upper) &&
      lower <= upper)
  ) {
    stop(
      "a range needs two numbers, `lower` no more than `upper`",
      call. = FALSE
    )
  }
  if (log && lower <= 0) {
    stop("a log range needs a positive `lower`", call. = FALSE)
  }
  structure(
    list(
      lower = lower,
      upper = upper,
      log = isTRUE(log),
      integer = isTRUE(integer)
    ),
    class = "tune_range"
  )
}

#' @export
print.tune_range <- function(x, ...) {
  cat(
    "<range ",
    format(x$lower),
    " to ",
    format(x$upper),
    if (x$log) ", log scale",
    if (x$integer) ", whole numbers",
    ">\n",
    sep = ""
  )
  invisible(x)
}

#' @rdname tune_range
#' @export
tune_space <- function(
  model = c("fit", "variants", "baseline", "tree", "ncrp"),
  labels = TRUE,
  flux = FALSE,
  method = c("rcrp", "static", "weekly"),
  slice_days = 7,
  dormant = FALSE,
  revival = FALSE
) {
  model <- match.arg(model)
  stop_unless(
    is.numeric(slice_days) &&
      length(slice_days) == 1 &&
      is.finite(slice_days) &&
      slice_days > 0,
    "`slice_days` must be one positive number"
  )
  # Time settings are searched in slices, written in days: half a slice to two
  # slices for the half-life (3.5 to 14 days on weekly slices), one to eight
  # for the dormant half-life (7 to 56 days on weekly slices).
  half_life_range <- tune_range(0.5 * slice_days, 2 * slice_days, log = TRUE)
  dormant_range <- tune_range(slice_days, 8 * slice_days, log = TRUE)
  # Revival (declared in advance, lineagedp-revival/PREDECLARED.md): its total
  # weight from 0 (off) to 3, below the scale of alpha so it stays weak, and the
  # days at which a lineage's share has halved from 2 slices to 52 (14 to 364
  # days on weekly slices), the span of real breaks in decklist data. The days
  # after which a pooled lineage is closed run from 4 times the shortest
  # revive_days to 8 times the longest (8 to 416 slices): a range cannot depend
  # on another tuned setting, so it is set in days, not as a multiple. The
  # fewest observations to be pooled run from 2 to 20, and the share of label
  # memory kept in the pool from 0 (none) to 1 (all), with labels only.
  revival_space <- list(
    revive = tune_range(0, 3),
    revive_days = tune_range(2 * slice_days, 52 * slice_days, log = TRUE),
    revive_max_days = tune_range(8 * slice_days, 416 * slice_days, log = TRUE),
    revive_min_obs = tune_range(2, 20, log = TRUE, integer = TRUE)
  )
  if (labels) revival_space$revive_label_weight <- tune_range(0, 1)
  if (model == "baseline") {
    method <- match.arg(method)
    space <- list(
      alpha = tune_range(1, 10, log = TRUE),
      beta = tune_range(0.01, 0.1, log = TRUE)
    )
    if (method == "rcrp") {
      space$half_life <- half_life_range
      if (revival) space <- c(space, revival_space)
    }
    if (method == "weekly") {
      space$link_threshold <- tune_range(0.2, 0.6)
      space$memory <- c(1, 2, 4, 8)
    }
    if (labels) space$label_weight <- tune_range(0, 2)
  } else if (model == "fit") {
    space <- list(
      alpha = tune_range(1, 10, log = TRUE),
      carry = tune_range(100, 2000, log = TRUE),
      half_life = half_life_range,
      beta = tune_range(0.01, 0.1, log = TRUE)
    )
    if (labels) {
      space$label_weight <- tune_range(0, 2)
    }
    if (flux) space$flux_carry <- tune_range(100, 500, log = TRUE)
    if (dormant) space$dormant_half_life <- dormant_range
    if (revival) space <- c(space, revival_space)
  } else if (model == "ncrp") {
    space <- list(
      gamma = tune_range(1, 10, log = TRUE),
      lambda = tune_range(0.2, 2, log = TRUE),
      stop = tune_range(0.2, 0.8),
      stop_strength = tune_range(0.3, 10, log = TRUE),
      carry = tune_range(100, 2000, log = TRUE),
      half_life = half_life_range,
      base = tune_range(10, 500, log = TRUE),
      beta = tune_range(0.01, 0.1, log = TRUE)
    )
    if (labels) space$label_weight <- tune_range(0, 2)
  } else if (model == "tree") {
    space <- list(
      evidence = tune_range(0.2, 2, log = TRUE),
      alpha = tune_range(0.1, 2, log = TRUE),
      carry = tune_range(100, 2000, log = TRUE),
      base = tune_range(10, 200, log = TRUE),
      min_size = c(3, 5, 8, 10),
      signature = c(1, 2, 3),
      hi = tune_range(0.75, 0.95),
      lo = tune_range(0.05, 0.25),
      regroup_share = tune_range(0.3, 0.8)
    )
  } else {
    space <- list(
      evidence = tune_range(0.2, 0.6),
      alpha = tune_range(0.1, 2, log = TRUE),
      carry = tune_range(100, 2000, log = TRUE),
      base = tune_range(10, 200, log = TRUE),
      min_size = c(3, 5, 8, 10)
    )
  }
  space
}

# ---- Methods ----------------------------------------------------------------

#' @export
print.lineage_tune <- function(x, ...) {
  r <- x$results
  ok <- is.na(r$error)
  what <- switch(
    x$model,
    fit = "lineage_fit()",
    variants = "lineage_variants()",
    tree = "lineage_tree()",
    ncrp = "lineage_ncrp()",
    baseline = paste0("lineage_baseline(method = \"", x$method, "\")")
  )
  cat(
    "Tuning ",
    what,
    ": ",
    nrow(r) - 1,
    " configurations (",
    if (x$search == "table") "from a table" else paste(x$search, "search"),
    ") and the current settings, ",
    length(x$seeds),
    " seed",
    if (length(x$seeds) > 1) "s",
    " each\n",
    sep = ""
  )
  cat(
    "  criteria:",
    paste(names(x$criteria), collapse = ", "),
    "(higher is better)\n"
  )
  if (any(!ok)) {
    cat("  ", sum(!ok), " configurations failed\n", sep = "")
  }
  show <- unique(c(1, x$best))
  tab <- r[
    show,
    c(
      names(x$space),
      names(x$criteria),
      count_name(x$model),
      if (x$model == "ncrp") "nodes"
    ),
    drop = FALSE
  ]
  rownames(tab) <- c("current", "recommended")[seq_along(show)]
  if (length(show) == 1) {
    rownames(tab) <- "current (recommended)"
  }
  print(format_table(tab), right = TRUE)
  invisible(x)
}

#' Summarise and plot a tuning run
#'
#' `summary()` lists the best configurations and, for each setting and
#' criterion, how much the criterion moves across the setting's range: the
#' spread of its mean between the lowest, middle and highest third of the values
#' tried (or between the values, for a setting with a few values), and the rank
#' correlation. Settings with a small spread are flat: any value in the range
#' does about as well.
#'
#' `plot()` draws:
#' * `type = "settings"`: each setting against a criterion.
#' * `type = "criteria"`: the first two criteria against each other, with the
#'   Pareto front joined up.
#' * `type = "pairs"`: every pair of criteria, and the count of lineages, in one
#'   grid; where they pull apart.
#' * `type = "count"`: each criterion against the number of lineages (or
#'   variants) a configuration finds. A criterion that rises with the count may
#'   be rewarding a fit that cuts the data finer.
#' * `type = "heatmap"`: the mean of a criterion over two `settings` (by default
#'   the first two tuned), for interactions the one-setting panels hide. Grid
#'   values are their own cells; ranges from a random search are cut into
#'   `bins`, and cells no configuration fell in are left blank (nothing is
#'   smoothed). Each cell shows its mean and, in brackets, how many
#'   configurations it holds. Best suited to a grid search.
#' * `type = "seeds"`: each criterion seed by seed for the `top` configurations
#'   by score and the current settings (the bar is the mean, the line the range
#'   over seeds): whether the recommendation is clearly better or within the
#'   noise between seeds.
#'
#' To see what the recommendation changes in the lineages themselves, refit with
#' [tune_refit()] and draw both with [plot_compare()].
#'
#' @param object,x A `lineage_tune` from [lineage_tune()].
#' @param top Number of configurations to list, best `score` first.
#' @param type The view; see the description.
#' @param criterion For `type = "settings"` and `"heatmap"`: the criterion shown
#'   (a name or number).
#' @param settings For `type = "heatmap"`: the two settings on the axes.
#' @param bins For `type = "heatmap"`: cells per range from a random search.
#' @param top For `type = "seeds"`: configurations shown besides the current
#'   settings.
#' @param ... Passed on to [graphics::plot()].
#'
#' @return `summary()`: an object of class `summary.lineage_tune`, a list with
#'   `top` (the best configurations), `effects` (one row per setting and
#'   criterion: `setting`, `criterion`, `spread` and `rho`) and `recommended`.
#'   `plot()`: `x`, invisibly.
#'
#' @examples
#' sim <- simulate_lineages(weeks = 8, obs_per_week = 30, seed = 1)
#' tuned <- lineage_tune(sim$data, sim$info$date, sim$info$label, n = 8)
#' summary(tuned)
#' plot(tuned)
#' plot(tuned, type = "criteria")
#' plot(tuned, type = "pairs")
#' plot(tuned, type = "count")
#' plot(tuned, type = "heatmap", settings = c("carry", "half_life"))
#' plot(tuned, type = "seeds")
#' @export
summary.lineage_tune <- function(object, top = 5, ...) {
  r <- object$results[is.na(object$results$error), , drop = FALSE]
  crit <- names(object$criteria)
  ordered <- r[order(-r$score, r$config), , drop = FALSE]
  top_rows <- utils::head(
    ordered[, c(
      "config",
      names(object$space),
      crit,
      count_name(object$model),
      "pareto",
      "score"
    )],
    top
  )

  effects <- do.call(
    rbind,
    lapply(names(object$space), function(s) {
      do.call(
        rbind,
        lapply(crit, function(k) {
          e <- setting_effect(r[[s]], r[[k]])
          data.frame(
            setting = s,
            criterion = k,
            spread = e[["spread"]],
            rho = e[["rho"]],
            stringsAsFactors = FALSE
          )
        })
      )
    })
  )
  first <- effects$criterion == crit[1]
  order_by <- stats::setNames(effects$spread[first], effects$setting[first])
  effects <- effects[
    order(-order_by[effects$setting], match(effects$criterion, crit)),
  ]
  rownames(effects) <- NULL

  structure(
    list(
      top = top_rows,
      effects = effects,
      recommended = object$recommended,
      criteria = crit,
      n = nrow(r)
    ),
    class = "summary.lineage_tune"
  )
}

#' @export
print.summary.lineage_tune <- function(x, ...) {
  cat(
    "Best ",
    nrow(x$top),
    " of ",
    x$n,
    " configurations (by mean percentile rank over ",
    paste(x$criteria, collapse = ", "),
    "):\n",
    sep = ""
  )
  print(format_table(x$top), row.names = FALSE, right = TRUE)
  cat(
    "\nHow much each criterion moves across each setting's range (spread of ",
    "the mean between thirds;\n",
    "rho: rank correlation). Biggest effect on ",
    x$criteria[1],
    " first:\n",
    sep = ""
  )
  e <- x$effects
  e$rho <- round(e$rho, 2)
  print(e, row.names = FALSE, right = TRUE, digits = 3)
  cat("\nRecommended:\n")
  rec <- x$recommended
  shown <- vapply(rec, show_value, character(1))
  cat(paste0("  ", names(rec), " = ", shown, collapse = "\n"), "\n")
  invisible(x)
}

#' @rdname summary.lineage_tune
#' @export
plot.lineage_tune <- function(
  x,
  type = c("settings", "criteria", "pairs", "count", "heatmap", "seeds"),
  criterion = 1,
  settings = NULL,
  bins = 5,
  top = 8,
  ...
) {
  type <- match.arg(type)
  switch(
    type,
    pairs = {
      tune_plot_pairs(x, ...)
      return(invisible(x))
    },
    count = {
      tune_plot_count(x, ...)
      return(invisible(x))
    },
    heatmap = {
      tune_plot_heatmap(
        x,
        settings = settings,
        criterion = criterion,
        bins = bins,
        ...
      )
      return(invisible(x))
    },
    seeds = {
      tune_plot_seeds(x, top = top, ...)
      return(invisible(x))
    }
  )
  r <- x$results[is.na(x$results$error), , drop = FALSE]
  crit <- names(x$criteria)
  best <- r$config == x$results$config[x$best]
  current <- r$config == 0
  col <- ifelse(best, "#C0392B", ifelse(r$pareto, "grey20", "grey60"))
  pch <- ifelse(current, 1, 16)
  cex <- ifelse(best | current, 1.8, 1.2)

  if (type == "criteria") {
    if (length(crit) < 2) {
      stop("`type = \"criteria\"` needs two or more criteria", call. = FALSE)
    }
    a <- r[[crit[1]]]
    b <- r[[crit[2]]]
    graphics::plot(
      a,
      b,
      col = col,
      pch = pch,
      cex = cex,
      xlab = crit[1],
      ylab = crit[2],
      ...
    )
    front <- which(r$pareto & !is.na(a) & !is.na(b))
    front <- front[order(a[front])]
    graphics::lines(a[front], b[front], col = "grey20", lty = 2)
    graphics::legend(
      "bottomleft",
      c("recommended", "current settings", "Pareto front", "other"),
      col = c("#C0392B", "grey20", "grey20", "grey60"),
      pch = c(16, 1, 16, 16),
      bty = "n",
      cex = 0.8
    )
    return(invisible(x))
  }

  if (is.numeric(criterion)) {
    criterion <- crit[criterion]
  }
  if (!(criterion %in% crit)) {
    stop(
      "`criterion` must be one of ",
      paste(crit, collapse = ", "),
      call. = FALSE
    )
  }
  settings <- names(x$space)
  k <- length(settings)
  cols <- ceiling(sqrt(k))
  old <- graphics::par(mfrow = c(ceiling(k / cols), cols), mar = c(4, 4, 1, 1))
  on.exit(graphics::par(old))
  for (s in settings) {
    v <- r[[s]]
    is_range <- inherits(x$space[[s]], "tune_range")
    log_axis <- if (is_range && x$space[[s]]$log) "x" else ""
    if (!is.numeric(v)) {
      v <- factor(v)
    }
    graphics::plot(
      as.numeric(v),
      r[[criterion]],
      col = col,
      pch = pch,
      cex = cex,
      log = log_axis,
      xlab = s,
      ylab = criterion,
      xaxt = if (is.factor(v)) "n" else "s",
      ...
    )
    if (is.factor(v)) {
      graphics::axis(1, at = seq_along(levels(v)), labels = levels(v))
    }
  }
  invisible(x)
}

# ---- Helpers ----------------------------------------------------------------

# Run code with a seed, leaving the global random number stream as it was.
with_seed <- function(seed, code) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) {
    old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit(
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else {
      rm(list = ".Random.seed", envir = globalenv())
    }
  )
  set.seed(seed)
  code
}

# Observations in the subtree of each node, from paths such as "3.7.12"; names
# are the nodes' paths.
ncrp_subtree_sizes <- function(paths) {
  parts <- strsplit(paths, ".", fixed = TRUE)
  prefixes <- unlist(lapply(parts, function(v) {
    vapply(seq_along(v), function(d) paste(v[seq_len(d)], collapse = "."), "")
  }))
  table(prefixes)
}

# The results column counting groups of 5 or more observations.
count_name <- function(model) {
  switch(model, variants = "variants", tree = "nodes", "lineages")
}

pseudo_settings <- function(model) {
  if (model %in% c("variants", "tree")) {
    character(0)
  } else {
    c("item_weight", "part_weight", "evidence")
  }
}

check_space <- function(space, target, model, fixed) {
  if (
    !is.list(space) ||
      inherits(space, "tune_range") ||
      (length(space) > 0 && is.null(names(space)))
  ) {
    stop(
      "`space` must be a named list of value vectors and tune_range()s",
      call. = FALSE
    )
  }
  allowed <- setdiff(
    c(names(formals(target)), pseudo_settings(model)),
    c(
      "data",
      "date",
      "label",
      "seed",
      "holdout",
      "fit",
      "cores",
      "verbose",
      "...",
      "method",
      "rng"
    )
  )
  unknown <- setdiff(names(space), allowed)
  if (length(unknown) > 0) {
    stop(
      "can't tune ",
      paste(unknown, collapse = ", "),
      ": not a setting of ",
      switch(
        model,
        fit = "lineage_fit()",
        variants = "lineage_variants()",
        baseline = "lineage_baseline()",
        tree = "lineage_tree()",
        ncrp = "lineage_ncrp()"
      ),
      call. = FALSE
    )
  }
  for (s in names(space)) {
    v <- space[[s]]
    if (
      !(inherits(v, "tune_range") ||
        (is.atomic(v) && length(v) >= 1 && !anyNA(v)))
    ) {
      stop(
        "`space$",
        s,
        "` must be a vector of values or a tune_range()",
        call. = FALSE
      )
    }
  }
  if ("item_weight" %in% names(space) && is.null(fixed$item_weights)) {
    stop(
      "tuning `item_weight` needs `item_weights` naming the items it applies ",
      "to",
      call. = FALSE
    )
  }
  if ("part_weight" %in% names(space) && is.null(fixed$part_weights)) {
    stop(
      "tuning `part_weight` needs `part_weights` naming the parts it applies ",
      "to",
      call. = FALSE
    )
  }
  space
}

check_criteria <- function(criteria, model, seeds, truth, space) {
  if (is.character(criteria)) {
    criteria <- as.list(criteria)
  }
  if (!is.list(criteria) || length(criteria) == 0) {
    stop("`criteria` must be a character vector or a list", call. = FALSE)
  }
  nm <- names(criteria)
  if (is.null(nm)) {
    nm <- rep("", length(criteria))
  }
  builtin <- c("heldout", "stability", "halves", "labels")
  for (k in seq_along(criteria)) {
    crit <- criteria[[k]]
    if (is.function(crit)) {
      if (nm[k] == "") {
        stop("scoring functions in `criteria` need names", call. = FALSE)
      }
    } else if (is.character(crit) && length(crit) == 1 && crit %in% builtin) {
      nm[k] <- if (nm[k] == "") crit else nm[k]
    } else {
      stop(
        "each criterion must be one of ",
        paste0("\"", builtin, "\"", collapse = ", "),
        " or a function",
        call. = FALSE
      )
    }
  }
  if (anyDuplicated(nm)) {
    stop("criteria need different names", call. = FALSE)
  }
  if (
    any(
      nm %in%
        c(
          "config",
          "lineages",
          "variants",
          "nodes",
          "pareto",
          "score",
          "seconds",
          "error",
          names(space)
        )
    )
  ) {
    stop(
      "a criterion can't share its name with a setting or a results column",
      call. = FALSE
    )
  }
  names(criteria) <- nm
  kinds <- vapply(
    criteria,
    function(x) if (is.function(x)) "" else x,
    character(1)
  )
  if ("heldout" %in% kinds && model == "variants") {
    stop(
      "`\"heldout\"` is for lineages only; lineage_variants() has no held-out ",
      "score",
      call. = FALSE
    )
  }
  # A tree's held-out score counts copies by their weights alone, not by
  # `evidence`, so trees fitted at different `evidence` stay comparable.
  if (
    "heldout" %in%
      kinds &&
      model != "tree" &&
      any(c("item_weight", "part_weight", "evidence") %in% names(space))
  ) {
    stop(
      "`\"heldout\"` can't compare fits that weight copies differently; drop ",
      "it from `criteria` to ",
      "tune item_weight, part_weight or evidence",
      call. = FALSE
    )
  }
  if ("stability" %in% kinds && length(seeds) < 2) {
    stop("`\"stability\"` needs two or more `seeds`", call. = FALSE)
  }
  if ("labels" %in% kinds && is.null(truth)) {
    stop("`\"labels\"` needs `truth`", call. = FALSE)
  }
  criteria
}

# The current value of each tuned setting: from `...`, else the model's default.
baseline_config <- function(space, target, fixed, model) {
  defaults <- formals(target)
  # A default that is a call, such as revive_max_days = 8 * revive_days, is
  # evaluated with the other settings as given in `...` or by their defaults.
  env <- new.env(parent = environment(target))
  for (n in names(defaults)) {
    if (!is.call(defaults[[n]]) && !is.symbol(defaults[[n]])) {
      assign(n, defaults[[n]], envir = env)
    }
  }
  list2env(fixed, envir = env)
  out <- lapply(names(space), function(s) {
    if (!is.null(fixed[[s]])) {
      return(fixed[[s]])
    }
    if (s == "evidence" && !(model %in% c("variants", "tree"))) {
      return(1)
    }
    if (s == "item_weight" || s == "part_weight") {
      w <- unique(fixed[[
        if (s == "item_weight") "item_weights" else "part_weights"
      ]])
      return(if (length(w) == 1) w else NA_real_)
    }
    d <- defaults[[s]]
    if (is.call(d)) {
      d <- eval(d, env)
    }
    if (is.null(d) && model == "variants") {
      temporal <- is.null(fixed$method) || fixed$method[1] == "temporal"
      d <- switch(
        s,
        carry = if (temporal) 500 else 50,
        evidence = if (temporal) 0.35 else 0.25,
        NA
      )
    }
    if (length(d) > 1) {
      d <- d[1]
    } # a choice like method = c("temporal", "pooled")
    if (is.null(d)) NA else d
  })
  names(out) <- names(space)
  as.data.frame(out, stringsAsFactors = FALSE)
}

draw_one <- function(v, k) {
  if (!inherits(v, "tune_range")) {
    return(v[sample.int(length(v), k, replace = TRUE)])
  }
  x <- if (v$log) {
    exp(stats::runif(k, log(v$lower), log(v$upper)))
  } else {
    stats::runif(k, v$lower, v$upper)
  }
  if (v$integer) round(x) else signif(x, 2)
}

random_configs <- function(space, n) {
  out <- lapply(space, draw_one, k = n)
  as.data.frame(out, stringsAsFactors = FALSE)
}

grid_configs <- function(space, points) {
  values <- lapply(space, function(v) {
    if (!inherits(v, "tune_range")) {
      return(v)
    }
    x <- if (v$log) {
      exp(seq(log(v$lower), log(v$upper), length.out = points))
    } else {
      seq(v$lower, v$upper, length.out = points)
    }
    unique(if (v$integer) round(x) else signif(x, 2))
  })
  expand.grid(values, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
}

# The arguments of one fit: the fixed ones, the configuration's settings, and
# the extra settings turned into weights.
fit_args <- function(config, fixed, data, tempering = TRUE) {
  config <- config[
    !vapply(config, function(v) length(v) == 1 && is.na(v), logical(1))
  ]
  args <- utils::modifyList(
    fixed,
    config[setdiff(names(config), c("item_weight", "part_weight", "evidence"))]
  )
  if (!is.null(config$item_weight)) {
    args$item_weights[] <- config$item_weight
  }
  if (!is.null(config$part_weight)) {
    args$part_weights[] <- config$part_weight
  }
  if (tempering && !is.null(config$evidence)) {
    # Tempering multiplies every copy. Scaling the counts does that without
    # touching the weights, which also say what the split guard reads.
    data$count <- as.numeric(data$count) * config$evidence
  } else if (!tempering && !is.null(config$evidence)) {
    args$evidence <- config$evidence
  }
  args$data <- data
  args
}

# The recommended settings as model arguments.
recommended_args <- function(rec, fixed, model) {
  rec <- rec[!vapply(rec, function(v) length(v) == 1 && is.na(v), logical(1))]
  if (!(model %in% c("variants", "tree"))) {
    if (!is.null(rec$item_weight)) {
      fixed$item_weights[] <- rec$item_weight
      rec$item_weight <- NULL
    }
    if (!is.null(rec$part_weight)) {
      fixed$part_weights[] <- rec$part_weight
      rec$part_weight <- NULL
    }
    if (!is.null(rec$evidence)) {
      if (rec$evidence != 1) {
        warning(
          "the recommended `evidence` is ",
          rec$evidence,
          "; the model has no such argument, so ",
          "multiply `count` in the data by it before refitting",
          call. = FALSE
        )
      }
      rec$evidence <- NULL
    }
  }
  utils::modifyList(fixed, rec)
}

# Agreement of two fits' partitions on the observations both fitted. For
# variants: within each lineage that either fit splits, weighted by its size; NA
# if neither splits any.
agreement <- function(a, b, model, across_fits = FALSE) {
  shared <- intersect(
    names(a$partition)[!is.na(a$partition)],
    names(b$partition)[!is.na(b$partition)]
  )
  if (!(model %in% c("variants", "tree"))) {
    return(adjusted_rand(a$partition[shared], b$partition[shared]))
  }
  # Splits of different lineage fits: their lineages don't correspond, so
  # compare whole paths (lineage and everything below it) over the observations
  # both placed.
  if (across_fits) {
    return(adjusted_rand(a$partition[shared], b$partition[shared]))
  }

  lin <- a$lineage[shared]
  split_a <- tapply(a$partition[shared], lin, function(p) length(unique(p)) > 1)
  split_b <- tapply(b$partition[shared], lin, function(p) length(unique(p)) > 1)
  either <- names(split_a)[split_a | split_b[names(split_a)]]
  if (length(either) == 0) {
    return(NA_real_)
  }
  per <- vapply(
    either,
    function(l) {
      o <- shared[lin == l]
      adjusted_rand(a$partition[o], b$partition[o])
    },
    numeric(1)
  )
  size <- vapply(either, function(l) sum(lin == l), numeric(1))
  sum(per * size) / sum(size)
}

# The stability score from the agreement of every pair of seeds. For variants
# and trees (split_model), a pair where neither fit splits anything has no
# agreement (NA) and is left out, as in the per-seed values; the score is NA
# only when no pair splits anything. Before 0.4.2 any such pair made the whole
# score NA, which with three or more seeds dropped configurations that split in
# some seeds.
stability_score <- function(ari, split_model) {
  out <- mean(ari, na.rm = split_model)
  if (is.nan(out)) NA_real_ else out
}

# Rows not beaten on every criterion at once (higher is better). Rows with a
# missing score are left out.
pareto_front <- function(scores) {
  ok <- stats::complete.cases(scores)
  front <- rep(FALSE, nrow(scores))
  for (i in which(ok)) {
    beaten <- FALSE
    for (j in which(ok)) {
      if (
        j != i &&
          all(scores[j, ] >= scores[i, ]) &&
          any(scores[j, ] > scores[i, ])
      ) {
        beaten <- TRUE
        break
      }
    }
    front[i] <- !beaten
  }
  front
}

# Mean percentile rank over the criteria (0 the worst on all, 1 the best on
# all). NA with any score missing.
rank_score <- function(scores) {
  ranks <- apply(scores, 2, function(s) {
    r <- rank(s, na.last = "keep", ties.method = "average")
    k <- sum(!is.na(s))
    if (k <= 1) ifelse(is.na(s), NA, 1) else (r - 1) / (k - 1)
  })
  ranks <- matrix(ranks, nrow = nrow(scores))
  rowMeans(ranks)
}

# Distance of each configuration from the current settings, to break ties: log
# ratio for positive numbers.
distance_from <- function(results, baseline, settings) {
  d <- numeric(nrow(results))
  for (s in settings) {
    v <- results[[s]]
    b <- baseline[[s]]
    if (is.na(b)) {
      next
    }
    d <- d +
      if (is.numeric(v) && all(v > 0) && b > 0) {
        abs(log(v / b))
      } else if (is.numeric(v)) {
        abs(v - b) / max(1e-12, diff(range(v)))
      } else {
        as.numeric(v != b)
      }
  }
  d
}

pick_best <- function(results, scores, select, space, baseline) {
  ok <- is.na(results$error) & stats::complete.cases(scores)
  if (!any(ok)) {
    ok <- is.na(results$error)
    warning(
      "no configuration has every criterion; recommending by those it has",
      call. = FALSE
    )
  }
  if (is.function(select)) {
    best <- select(results)
    if (
      !(is.numeric(best) &&
        length(best) == 1 &&
        best >= 1 &&
        best <= nrow(results))
    ) {
      stop("`select` must return one row number of the results", call. = FALSE)
    }
    return(as.integer(best))
  }
  dist <- distance_from(results, baseline, names(space))
  if (select == "balanced") {
    cand <- which(ok & results$pareto)
    if (length(cand) == 0) {
      cand <- which(ok)
    }
    s <- results$score[cand]
    s[is.na(s)] <- -Inf
    cand <- cand[order(-s, dist[cand])]
    return(cand[1])
  }
  cand <- which(ok)
  keys <- c(
    lapply(seq_len(ncol(scores)), function(k) -scores[cand, k]),
    list(dist[cand])
  )
  cand[do.call(order, keys)][1]
}

# How much a criterion moves across a setting: spread of its mean between thirds
# of the values (or between the values, when there are 3 or fewer), and
# Spearman's rho for numbers.
setting_effect <- function(v, y) {
  ok <- !is.na(y) & !is.na(v)
  v <- v[ok]
  y <- y[ok]
  if (length(y) < 2 || length(unique(v)) < 2) {
    return(c(spread = 0, rho = NA_real_))
  }
  if (is.numeric(v) && length(unique(v)) > 3) {
    bins <- cut(rank(v, ties.method = "first"), 3, labels = FALSE)
  } else {
    bins <- as.character(v)
  }
  means <- tapply(y, bins, mean)
  rho <- if (is.numeric(v) && stats::sd(y) > 0) {
    suppressWarnings(stats::cor(v, y, method = "spearman"))
  } else {
    NA_real_
  }
  c(spread = diff(range(means)), rho = rho)
}

show_value <- function(v) {
  if (!is.atomic(v)) {
    return(paste0("<", class(v)[1], ">"))
  }
  if (is.null(names(v))) {
    return(paste(format(v), collapse = ", "))
  }
  shown <- paste0(names(v), " = ", format(v))
  if (length(v) > 3) {
    shown <- c(shown[1:3], paste("...", length(v) - 3, "more"))
  }
  paste0("c(", paste(shown, collapse = ", "), ")")
}

format_table <- function(tab) {
  for (k in names(tab)) {
    if (is.numeric(tab[[k]])) tab[[k]] <- signif(tab[[k]], 4)
  }
  tab
}

# Run fn over xs: through future.apply when a parallel plan is set, else forked
# or socket workers.
run_jobs <- function(xs, fn, cores, backend, progress = NULL) {
  if (backend == "auto") {
    backend <- if (
      requireNamespace("future.apply", quietly = TRUE) &&
        requireNamespace("future", quietly = TRUE) &&
        future::nbrOfWorkers() > 1
    ) {
      "future"
    } else if (cores > 1) {
      if (.Platform$OS.type == "unix") "multicore" else "cluster"
    } else {
      "sequential"
    }
  }
  if (!is.null(progress)) {
    return(run_jobs_progress(xs, fn, cores, backend, progress))
  }
  switch(
    backend,
    sequential = lapply(xs, fn),
    multicore = {
      if (.Platform$OS.type != "unix") {
        stop("`backend = \"multicore\"` needs Linux or macOS", call. = FALSE)
      }
      parallel::mclapply(xs, fn, mc.cores = cores, mc.preschedule = FALSE)
    },
    cluster = {
      cl <- parallel::makePSOCKcluster(cores)
      on.exit(parallel::stopCluster(cl))
      parallel::clusterEvalQ(cl, library(lineagedp))
      parallel::parLapplyLB(cl, xs, fn)
    },
    future = {
      if (!requireNamespace("future.apply", quietly = TRUE)) {
        stop(
          "`backend = \"future\"` needs the future.apply package",
          call. = FALSE
        )
      }
      future_jobs(xs, fn)
    }
  )
}

# future_lapply() that leaves the session's random number stream as it was. With
# future.seed = TRUE, which keeps future from warning about the fits' draws, it
# would move the stream on. Each fit sets its generator from its own seed.
future_jobs <- function(xs, fn) {
  caller <- session_rng()
  on.exit(restore_session_rng(caller))
  future.apply::future_lapply(xs, fn, future.seed = TRUE)
}

# run_jobs() with a progress callback, `progress(i, result)`, called in this
# process as each job is collected. Every job is the same call as without
# progress (each fit carries its own seed), so the results are the same.
# Sequential and multicore report each job as it finishes; cluster and future
# run batches of one job per worker, since their apply functions give nothing
# back until every job is done.
run_jobs_progress <- function(xs, fn, cores, backend, progress) {
  if (backend == "sequential") {
    out <- vector("list", length(xs))
    for (i in seq_along(xs)) {
      out[i] <- list(fn(xs[[i]]))
      progress(i, out[[i]])
    }
    return(out)
  }
  if (backend == "multicore") {
    if (.Platform$OS.type != "unix") {
      stop("`backend = \"multicore\"` needs Linux or macOS", call. = FALSE)
    }
    return(mc_pool(xs, fn, cores, progress))
  }
  if (
    backend == "future" && !requireNamespace("future.apply", quietly = TRUE)
  ) {
    stop("`backend = \"future\"` needs the future.apply package", call. = FALSE)
  }
  if (backend == "cluster") {
    cl <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, library(lineagedp))
    apply_batch <- function(b) parallel::parLapplyLB(cl, b, fn)
    width <- cores
  } else {
    apply_batch <- function(b) future_jobs(b, fn)
    width <- max(1L, as.integer(future::nbrOfWorkers()))
  }
  out <- vector("list", length(xs))
  for (batch in split(seq_along(xs), ceiling(seq_along(xs) / width))) {
    res <- apply_batch(xs[batch])
    for (k in seq_along(batch)) {
      out[batch[k]] <- list(res[[k]])
      progress(batch[k], res[[k]])
    }
  }
  out
}

# A pool of forked processes: at most `cores` jobs at once, each started as
# another finishes, like mclapply(mc.preschedule = FALSE), but collected one by
# one so that `on_done(i, result)` runs here as each finishes. A process that
# dies gives NULL, as mclapply does.
mc_pool <- function(xs, fn, cores, on_done) {
  out <- vector("list", length(xs))
  running <- list() # the parallel jobs, named by process id
  index <- integer() # their positions in xs, named the same
  next_job <- 1L
  on.exit(
    if (length(running) > 0) {
      tools::pskill(as.integer(names(running)))
      parallel::mccollect(running, wait = TRUE)
    }
  )
  while (next_job <= length(xs) || length(running) > 0) {
    while (length(running) < cores && next_job <= length(xs)) {
      job <- parallel::mcparallel(fn(xs[[next_job]]))
      running[[as.character(job$pid)]] <- job
      index[[as.character(job$pid)]] <- next_job
      next_job <- next_job + 1L
    }
    done <- parallel::mccollect(running, wait = FALSE, timeout = 1)
    for (pid in names(done)) {
      i <- index[[pid]]
      out[i] <- list(done[[pid]])
      running[[pid]] <- NULL
      index <- index[names(index) != pid]
      on_done(i, out[[i]])
    }
  }
  out
}

# A progress callback for `total` jobs: each call prints the jobs done, the time
# elapsed and the time left at the pace so far. `detail(i, result)`, if given,
# adds a note on the job.
progress_reporter <- function(total, what, detail = NULL) {
  started <- proc.time()[["elapsed"]]
  done <- 0L
  function(i, result) {
    done <<- done + 1L
    elapsed <- proc.time()[["elapsed"]] - started
    left <- elapsed / done * (total - done)
    line <- sprintf(
      "%d/%d %s done, %s elapsed",
      done,
      total,
      what,
      format_seconds(elapsed)
    )
    if (done < total) {
      line <- paste0(line, ", about ", format_seconds(left), " left")
    }
    if (!is.null(detail)) {
      line <- paste0(line, " (", detail(i, result), ")")
    }
    message(line)
  }
}

format_seconds <- function(s) {
  s <- round(s)
  if (s < 60) {
    return(paste0(s, "s"))
  }
  if (s < 3600) {
    return(sprintf("%dm %02ds", s %/% 60, s %% 60))
  }
  sprintf("%dh %02dm", s %/% 3600, (s %% 3600) %/% 60)
}
