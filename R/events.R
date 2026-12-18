#' Births, splits, offshoots, merges, returns and deaths of lineages
#'
#' Reads a fit as a list of events, one row per event, in date order. These are
#' the events a lineage timeline shows ([plot.lineage_fit()] with `type =
#' "timeline"`).
#'
#' Splits and merges are what the sampler did, read from the fit. Offshoots are
#' inferred: the plain Gibbs sampler never splits a lineage (it opens every new
#' lineage from the base measure, with no parent), so a new lineage that looks
#' like an existing one is marked as an offshoot of it, by item mix or by label.
#'
#' @section Events:
#' \describe{
#'   \item{`birth`}{A lineage's first slice with observations (other than in the
#'     first slice of the fit, where every lineage is `present`).}
#'   \item{`split`}{The lineage was opened by an accepted split-merge split of
#'     `other` (fits with `split_merge` above 0; from the fit's `splits`).}
#'   \item{`offshoot`}{Inferred, not done by the sampler: a birth whose first
#'     observations look like an existing lineage, `other`. With `data`, `other`
#'     is the lineage with observations in the slice before whose item mix is
#'     nearest the newborn's first-slice mix, if their Hellinger distance is at
#'     most `near`. Without `data`, it is the lineage of the slice before or the
#'     same slice that most often carries the newborn's most common label in its
#'     first slice. A birth that matches neither way stays a `birth`.}
#'   \item{`merge`}{From the fit's `merges` (fits with `merge = TRUE`):
#'     `lineage` joined `other` from this slice on.}
#'   \item{`return`}{A lineage has observations again after `gap` or more slices
#'   without any.}
#'   \item{`death`}{The slice at whose end the sampler closed the lineage for
#'   good, so that it can no longer come back as itself (from the fit's
#'   `closed`): its carried size fell below `min_mass` and it did not go into
#'   the revival pool, or it was in the pool longer than `revive_max_days`.
#'   Until then a quiet lineage is dormant, and one still open at the end of the
#'   fit, in the pool or not, has no death. A merged lineage ends with its
#'   `merge` instead. Fits without `closed` (made before it was recorded, the
#'   static and weekly baselines, and updates of such fits) date a death by the
#'   lineage's last slice with observations, if that is not the last slice of
#'   the fit. `last_seen` is the lineage's last slice with observations either
#'   way.}
#' }
#'
#' Small lineages are mostly noise: only lineages with `min_n` or more
#' observations get events.
#'
#' @param fit A `lineage_fit`.
#' @param data Optional: the data the fit was made from, as for [lineage_fit()].
#'   With it, offshoots are found by item mix rather than by label.
#' @param item_weights,part_weights Weights for the item mixes. By default, the
#'   fit's own.
#' @param min_n Lineages with fewer observations are left out.
#' @param gap Slices without observations after which a lineage's next
#'   observation is a `return`.
#' @param near Largest Hellinger distance between a newborn lineage and the
#'   lineage it came from for an `offshoot`. In the simulations an offshoot that
#'   swaps four core items is about 0.55 from its parent, and unrelated lineages
#'   0.8 or more apart.
#'
#' @return A data frame with one row per event: `slice`, `date` (the slice's
#'   first day), `event`, `lineage`, `other` (the parent of a split or offshoot,
#'   or the lineage a merge joined; `NA` otherwise), `distance` (Hellinger
#'   distance of an offshoot found by item mix; `NA` otherwise), `last_seen`
#'   (for a death, the lineage's last slice with observations; `NA` otherwise)
#'   and `label` (the lineage's most common label).
#'
#' @examples
#' sim <- simulate_lineages(
#'   weeks = 16,
#'   obs_per_week = 40,
#'   offshoots = 8,
#'   seed = 1
#' )
#' fit <- lineage_fit(
#'   sim$data,
#'   sim$info$date,
#'   sim$info$label,
#'   item_weights = sim$item_weights,
#'   part_weights = sim$part_weights
#' )
#' lineage_events(fit, sim$data)
#' @export
lineage_events <- function(
  fit,
  data = NULL,
  item_weights = fit$params$item_weights,
  part_weights = fit$params$part_weights,
  min_n = 5,
  gap = 2,
  near = 0.65
) {
  stopifnot(inherits(fit, "lineage_fit"))
  # Lineages as they were in their own slices: a merged lineage keeps its id up
  # to the merge.
  obs <- fit$obs
  if (!is.null(obs$lineage_raw)) {
    obs$lineage <- obs$lineage_raw
  }
  obs <- obs[!is.na(obs$lineage), ]

  sizes <- table(obs$lineage)
  keep <- as.integer(names(sizes)[sizes >= min_n])
  n_slices <- nrow(fit$slices)
  label_of <- function(l) {
    labs <- obs$label[obs$lineage == l & !is.na(obs$label) & obs$label != ""]
    if (length(labs) == 0) NA_character_ else names(which.max(table(labs)))
  }

  # Slices each lineage has observations in.
  present <- tapply(
    obs$slice,
    obs$lineage,
    function(s) sort(unique(s)),
    simplify = FALSE
  )

  mixes <- NULL
  if (!is.null(data)) {
    row_obs <- match(as.character(data$obs), obs$obs)
    ok <- !is.na(row_obs)
    group <- paste(obs$lineage[row_obs[ok]], obs$slice[row_obs[ok]])
    mixes <- item_mix(
      data[ok, , drop = FALSE],
      group,
      item_weights,
      part_weights
    )
  }

  events <- list()
  add <- function(
    slice,
    event,
    lineage,
    other = NA_integer_,
    distance = NA_real_,
    last_seen = NA_integer_
  ) {
    events[[length(events) + 1]] <<- data.frame(
      slice = as.integer(slice),
      event = event,
      lineage = as.integer(lineage),
      other = as.integer(other),
      distance = distance,
      last_seen = as.integer(last_seen),
      stringsAsFactors = FALSE
    )
  }

  splits <- fit$splits
  for (l in keep) {
    s <- present[[as.character(l)]]
    first <- s[1]
    done <- !is.null(splits) && l %in% splits$lineage
    if (done) {
      sp <- splits[splits$lineage == l, ][1, ]
      add(sp$slice, "split", l, sp$parent)
    } else if (first > 1) {
      parent <- NA_integer_
      distance <- NA_real_
      # Candidate parents: lineages with observations in the slice before, other
      # than this one.
      before <- setdiff(keep, l)
      before <- before[vapply(
        before,
        function(o) (first - 1) %in% present[[as.character(o)]],
        logical(1)
      )]
      if (length(before) > 0) {
        if (!is.null(mixes)) {
          own <- mixes[paste(l, first), ]
          d <- vapply(
            before,
            function(o) hellinger(own, mixes[paste(o, first - 1), ]),
            numeric(1)
          )
          if (min(d) <= near) {
            parent <- before[which.min(d)]
            distance <- min(d)
          }
        } else {
          labs <- obs$label[obs$lineage == l & obs$slice == first]
          labs <- labs[!is.na(labs) & labs != ""]
          if (length(labs) > 0) {
            top <- names(which.max(table(labs)))
            carriers <- obs$lineage[
              obs$slice %in%
                c(first - 1, first) &
                obs$label %in% top &
                obs$lineage %in% before
            ]
            if (length(carriers) > 0) {
              parent <- as.integer(names(which.max(table(carriers))))
            }
          }
        }
      }
      if (is.na(parent)) {
        add(first, "birth", l)
      } else {
        add(first, "offshoot", l, parent, distance)
      }
    } else {
      add(first, "present", l)
    }

    returns <- s[-1][diff(s) > gap]
    for (r in returns) {
      add(r, "return", l)
    }

    # A lineage is dormant until it can no longer come back as itself: it dies
    # in the slice at whose end the sampler closed it (fit$closed). One still
    # open at the end of the data, in the revival pool or not, has not died,
    # and a merged lineage ends with its merge. Fits without the table (made
    # before it was recorded, and the static and weekly baselines) date a
    # death by the last slice with observations, as before.
    last <- s[length(s)]
    if (is.null(fit$closed)) {
      if (last < n_slices) add(last, "death", l, last_seen = last)
    } else {
      gone <- fit$closed$slice[fit$closed$lineage == l]
      if (length(gone)) add(min(gone), "death", l, last_seen = last)
    }
  }

  if (!is.null(fit$merges) && nrow(fit$merges) > 0) {
    m <- fit$merges[fit$merges$merged %in% keep | fit$merges$into %in% keep, ]
    for (i in seq_len(nrow(m))) {
      add(m$slice[i], "merge", m$merged[i], m$into[i])
    }
  }

  if (length(events) == 0) {
    out <- data.frame(
      slice = integer(),
      date = as.Date(character()),
      event = character(),
      lineage = integer(),
      other = integer(),
      distance = numeric(),
      last_seen = integer(),
      label = character(),
      stringsAsFactors = FALSE
    )
    return(out)
  }

  out <- do.call(rbind, events)
  out$date <- fit$slices$from[out$slice]
  out$label <- vapply(out$lineage, label_of, character(1))
  order_of <- c(
    present = 1,
    birth = 2,
    split = 3,
    offshoot = 4,
    `return` = 5,
    merge = 6,
    death = 7
  )
  out <- out[order(out$slice, order_of[out$event], out$lineage), ]
  out <- out[, c(
    "slice",
    "date",
    "event",
    "lineage",
    "other",
    "distance",
    "last_seen",
    "label"
  )]
  rownames(out) <- NULL
  out
}
