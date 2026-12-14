#' Summarise a fit
#'
#' What a fit found, in one place: how many lineages (and variants), the events
#' of their history (births, splits, offshoots, merges, returns and deaths, from
#' [lineage_events()]; splits are the sampler's own, offshoots are inferred),
#' the biggest lineages with their signature items, the settings used and some
#' diagnostics.
#'
#' @param object A `lineage_fit`.
#' @param data Optional: the data the fit was made from, as for [lineage_fit()].
#'   With it, the summary lists each top lineage's signature items, and
#'   offshoots are found by item mix.
#' @param variants Optional `lineage_variants` from [lineage_variants()], for
#'   the variant counts.
#' @param top Lineages to list.
#' @param min_n Lineages with fewer observations are counted as small and get no
#'   events.
#' @param items Signature items listed per lineage.
#' @param ... Not used.
#'
#' @return An object of class `summary.lineage_fit`, a list with `overview` (a
#'   named list of counts and dates), `events` (from [lineage_events()]),
#'   `event_counts`, `top` (a data frame of the `top` biggest lineages:
#'   `lineage`, `label`, `n`, `share` of all fitted observations, `peak` share
#'   in one slice, `first`, `last`, `variants` and `signature`), `settings` (a
#'   named list) and `diagnostics` (a named list). Its print method shows them.
#'
#' @examples
#' sim <- simulate_lineages(
#'   weeks = 12,
#'   obs_per_week = 40,
#'   offshoots = 6,
#'   seed = 1
#' )
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' summary(fit)
#' summary(fit, data = sim$data)
#' @export
summary.lineage_fit <- function(
  object,
  data = NULL,
  variants = NULL,
  top = 5,
  min_n = 5,
  items = 5,
  ...
) {
  fit <- object
  p <- fit$params
  fitted <- fit$obs[!is.na(fit$obs$lineage), ]
  all <- lineages(fit)
  big <- all[all$n >= min_n, ]

  overview <- list(
    observations = nrow(fit$obs),
    fitted = nrow(fitted),
    held_out = if (is.null(fit$heldout)) 0L else nrow(fit$heldout),
    slices = nrow(fit$slices),
    slice_days = p$slice_days,
    from = min(fit$slices$from),
    to = max(fit$slices$from) + p$slice_days - 1,
    lineages = nrow(all),
    big_lineages = nrow(big),
    min_n = min_n,
    variants = NULL,
    split_lineages = NULL
  )
  if (!is.null(variants)) {
    stopifnot(inherits(variants, "lineage_variants"))
    per_lineage <- tapply(
      variants$variants$variant,
      variants$variants$lineage,
      max
    )
    overview$variants <- sum(per_lineage)
    overview$split_lineages <- sum(per_lineage > 1)
  }

  events <- lineage_events(fit, data, min_n = min_n)
  kinds <- c("birth", "split", "offshoot", "merge", "return", "death")
  event_counts <- vapply(kinds, function(k) sum(events$event == k), integer(1))

  shares <- lineage_shares(fit)
  head_ <- utils::head(big, top)
  peak <- if (nrow(head_) > 0) {
    apply(shares[, as.character(head_$lineage), drop = FALSE], 2, max)
  } else {
    numeric()
  }
  top_table <- data.frame(
    lineage = head_$lineage,
    label = head_$label,
    n = head_$n,
    share = head_$n / max(1, nrow(fitted)),
    peak = unname(peak),
    first = head_$first,
    last = head_$last,
    stringsAsFactors = FALSE
  )
  if (!is.null(variants)) {
    top_table$variants <- as.integer(per_lineage[as.character(head_$lineage)])
    top_table$variants[is.na(top_table$variants)] <- 1L
  }
  if (!is.null(data) && nrow(head_) > 0) {
    sig <- signature_items(
      fit,
      data,
      top = items,
      lineages = head_$lineage,
      min_n = min_n
    )
    top_table$signature <- vapply(
      head_$lineage,
      function(l) {
        paste(sig$item[sig$lineage == l], collapse = ", ")
      },
      character(1)
    )
  }

  settings <- p[c(
    "carry",
    "flux_carry",
    "flux_days",
    "half_life",
    "slice_days",
    "alpha",
    "beta",
    "label_weight",
    "label_beta",
    "min_label",
    "group_start",
    "min_mass",
    "sweeps",
    "seed",
    "merge",
    "split_merge"
  )]
  settings$flux_dates <- p$flux_dates
  settings$flux_detect <- if (is.null(p$flux_detect)) 0 else p$flux_detect
  settings$flux_slices <- sum(fit$slices$flux)
  settings$labels_used <- length(p$labels_used)
  settings$item_weights <- length(p$item_weights)
  settings$part_weights <- p$part_weights

  diag <- slice_diagnostics(fit, min_n)
  small <- all$lineage[all$n < min_n]
  diagnostics <- list(
    lineages_per_slice = mean(diag$lineages[diag$n > 0]),
    small_lineages = length(small),
    small_share = mean(fitted$lineage %in% small),
    singletons = sum(all$n == 1),
    merges = if (is.null(fit$merges)) NULL else nrow(fit$merges),
    split_merge = fit$split_merge,
    heldout = if (is.null(fit$heldout)) {
      NULL
    } else {
      c(ahead = mean(fit$heldout$ahead), within = mean(fit$heldout$within))
    }
  )

  structure(
    list(
      overview = overview,
      events = events,
      event_counts = event_counts,
      offshoots_by_items = !is.null(data),
      top = top_table,
      settings = settings,
      diagnostics = diagnostics
    ),
    class = "summary.lineage_fit"
  )
}

#' @rdname summary.lineage_fit
#' @param x A `summary.lineage_fit`.
#' @export
print.summary.lineage_fit <- function(x, ...) {
  o <- x$overview
  s <- x$settings
  d <- x$diagnostics

  cat("Temporal DP fit, ", format(o$from), " to ", format(o$to), "\n", sep = "")
  cat(
    "  ",
    o$fitted,
    " observations fitted",
    if (o$held_out > 0) paste0(", ", o$held_out, " held out") else "",
    ", in ",
    o$slices,
    " slices of ",
    o$slice_days,
    " days\n",
    sep = ""
  )
  cat(
    "  ",
    o$lineages,
    " lineages, ",
    o$big_lineages,
    " with ",
    o$min_n,
    " or more observations",
    sep = ""
  )
  if (!is.null(o$variants)) {
    cat(
      "; ",
      o$variants,
      " variants (",
      o$split_lineages,
      " lineages split)",
      sep = ""
    )
  }
  cat(
    "\n\nEvents (lineages with ",
    o$min_n,
    " or more observations):\n  ",
    sep = ""
  )
  cat(
    paste0(names(x$event_counts), "s ", x$event_counts, collapse = ", "),
    "\n",
    sep = ""
  )
  if (x$event_counts[["offshoot"]] > 0 || s$split_merge == 0) {
    cat(
      "  Splits are the sampler's own",
      if (s$split_merge == 0) " (none without split_merge)" else "",
      "; offshoots are inferred from ",
      if (x$offshoots_by_items) "item mix" else "labels",
      "\n",
      sep = ""
    )
  }

  if (nrow(x$top) > 0) {
    cat("\nBiggest lineages:\n")
    t <- x$top
    shown <- data.frame(
      lineage = t$lineage,
      label = ifelse(is.na(t$label), "", t$label),
      n = t$n,
      share = sprintf("%.1f%%", 100 * t$share),
      peak = sprintf("%.1f%%", 100 * t$peak),
      from = format(t$first),
      to = format(t$last),
      stringsAsFactors = FALSE
    )
    if (!is.null(t$variants)) {
      shown$variants <- t$variants
    }
    print(shown, row.names = FALSE, right = FALSE)
    if (!is.null(t$signature)) {
      cat("\nSignature items:\n")
      for (i in seq_len(nrow(t))) {
        cat(
          "  ",
          t$lineage[i],
          ": ",
          if (nzchar(t$signature[i])) t$signature[i] else "(none)",
          "\n",
          sep = ""
        )
      }
    }
  }

  cat("\nSettings:\n")
  flux <- if (length(s$flux_dates) > 0) {
    paste0(
      ", flux_carry ",
      s$flux_carry,
      " for ",
      s$flux_days,
      " days after ",
      length(s$flux_dates),
      " date(s)"
    )
  } else if (isTRUE(s$flux_detect > 0)) {
    paste0(
      ", flux_carry ",
      s$flux_carry,
      " in ",
      s$flux_slices,
      " detected slice(s) (prior ",
      s$flux_detect,
      ")"
    )
  } else {
    ""
  }
  cat(
    "  carry ",
    s$carry,
    flux,
    ", half_life ",
    s$half_life,
    ", alpha ",
    s$alpha,
    ", beta ",
    s$beta,
    "\n",
    sep = ""
  )
  cat(
    "  labels ",
    if (s$labels_used > 0) {
      paste(s$labels_used, "used, label_weight", s$label_weight)
    } else {
      "not used"
    },
    ", group_start ",
    s$group_start,
    ", sweeps ",
    s$sweeps,
    ", seed ",
    s$seed,
    "\n",
    sep = ""
  )
  cat(
    "  merge ",
    s$merge,
    ", split_merge ",
    s$split_merge,
    ", item weights ",
    s$item_weights,
    if (length(s$part_weights) > 0) {
      paste0(
        ", part weights ",
        paste(
          names(s$part_weights),
          s$part_weights,
          sep = " = ",
          collapse = ", "
        )
      )
    } else {
      ""
    },
    "\n",
    sep = ""
  )

  cat("\nDiagnostics:\n")
  cat(
    "  ",
    sprintf("%.1f", d$lineages_per_slice),
    " lineages per slice; ",
    d$small_lineages,
    " small lineages (",
    d$singletons,
    " singletons) hold ",
    sprintf("%.1f%%", 100 * d$small_share),
    " of observations\n",
    sep = ""
  )
  if (!is.null(d$merges)) {
    cat("  ", d$merges, " merges\n", sep = "")
  }
  if (!is.null(d$split_merge)) {
    sm <- d$split_merge
    cat(
      "  split-merge: ",
      paste0(sm$move, " ", sm$taken, "/", sm$tried, collapse = ", "),
      " taken; ",
      sm$guarded[sm$move == "split"],
      " splits guarded\n",
      sep = ""
    )
  }
  if (!is.null(d$heldout)) {
    cat(
      "  held out: mean log predictive ahead ",
      round(d$heldout[["ahead"]], 2),
      ", within ",
      round(d$heldout[["within"]], 2),
      "\n",
      sep = ""
    )
  }
  invisible(x)
}
