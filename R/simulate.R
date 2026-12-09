#' Simulate dated observations with known lineages
#'
#' Makes test data where the truth is known, so a fit can be scored against it. Lineages drift (swap a
#' core item now and then), new lineages are born, one can split off from another, and a flux event
#' can make every lineage change several items at once. All item and lineage names are invented.
#'
#' Each lineage has 14 core items (36 copies in all), 5 low-weight items that every observation of it
#' holds in fixed counts (24 copies), and 7 items in a secondary part (15 copies). Each observation
#' moves a few copies around within its core and secondary items, the way two people running the same
#' deck tune it differently. The layout copies a card game's (cards, lands and a sideboard), but nothing
#' in the model depends on it.
#'
#' @param weeks Number of weeks.
#' @param obs_per_week Observations per week.
#' @param lineages Number of lineages at the start.
#' @param births Weeks (from 2 on) in which a new lineage is born.
#' @param offshoots Weeks in which a live lineage gets an offshoot: a new lineage with the parent's
#'   items but `offshoot_items` core items swapped. The parent goes on alongside it.
#' @param offshoot_items Core items swapped in an offshoot.
#' @param drift Chance, per lineage and week, that one core item is swapped for a new one.
#' @param flux_week Optional week in which every lineage swaps `flux_items` core items at once.
#' @param flux_items Core items swapped in `flux_week`.
#' @param unlabelled Share of observations with no label.
#' @param mislabelled Share of observations that carry another lineage's label.
#' @param start Date of the first day.
#' @param seed Seed for R's random number generator. The global generator state is restored after.
#'
#' @return A list with:
#' \describe{
#'   \item{`data`}{Long data frame for [lineage_fit()]: `obs`, `item`, `count` and `part`
#'     (`"primary"` or `"secondary"`).}
#'   \item{`info`}{One row per observation: `obs`, `date`, `label`, and the true `lineage`.}
#'   \item{`item_weights`}{The low-weight items, each at 0.3, ready for [lineage_fit()].}
#'   \item{`part_weights`}{`c(secondary = 0.55)`, ready for [lineage_fit()].}
#'   \item{`flux_date`}{The first day of `flux_week`, or `NULL`.}
#' }
#'
#' @examples
#' sim <- simulate_lineages(weeks = 6, obs_per_week = 20)
#' head(sim$data)
#' table(sim$info$lineage)
#' @export
simulate_lineages <- function(weeks = 26,
                              obs_per_week = 60,
                              lineages = 6,
                              births = c(6, 18),
                              offshoots = 10,
                              offshoot_items = 4,
                              drift = 0.3,
                              flux_week = NULL,
                              flux_items = 3,
                              unlabelled = 0.1,
                              mislabelled = 0.03,
                              start = as.Date("2031-11-03"),
                              seed = 1) {
  # Don't disturb the caller's random number stream.
  if (exists(".Random.seed", envir = globalenv())) {
    old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  }
  set.seed(seed)

  # NB: the order of the random draws below fixes the simulated data for a seed. Changing it changes
  # every example and test that uses the simulator.

  item_pool <- sprintf("Item %03d", 1:150)
  low_pool <- sprintf("Base %02d", 1:16)

  adjectives <- c("Amber", "Basalt", "Cinder", "Dusk", "Ember", "Frost",
                  "Gale", "Hollow", "Iron", "Jade", "Kelp", "Lumen")
  nouns <- c("Alpha", "Beta", "Gamma", "Delta", "Epsilon", "Zeta")
  lineage_name <- function(k) {
    paste(adjectives[(k - 1) %% length(adjectives) + 1], nouns[(k - 1) %% length(nouns) + 1])
  }

  core_counts <- c(4, 4, 4, 4, 4, 3, 3, 3, 2, 2, 1, 1, 1, 0)
  secondary_counts <- c(3, 3, 2, 2, 2, 2, 1)
  low_counts <- c(8, 6, 4, 4, 2)

  new_lineage <- function(k, born) {
    items <- sample(item_pool, 21)
    list(
      name = lineage_name(k),
      core = items[1:14],
      secondary = items[15:21],
      low = sample(low_pool, 5),
      born = born,
      share = stats::rgamma(1, 4)  # popularity
    )
  }

  # Replace one of the first 13 core items with an item the lineage doesn't hold yet. The 14th, which
  # starts with no copies, is never swapped.
  swap_item <- function(d) {
    j <- sample(13, 1)
    d$core[j] <- sample(setdiff(item_pool, c(d$core, d$secondary)), 1)
    d
  }

  # Move one copy from item a to item b, keeping counts between 0 and 4.
  move_copies <- function(counts, times) {
    for (s in seq_len(times)) {
      ab <- sample(length(counts), 2)
      if (counts[ab[1]] > 0 && counts[ab[2]] < 4) counts[ab] <- counts[ab] + c(-1, 1)
    }
    counts
  }

  live <- lapply(seq_len(lineages), new_lineage, born = 1)
  rows <- vector("list", weeks * obs_per_week)
  info <- vector("list", weeks * obs_per_week)
  id <- 0

  for (w in seq_len(weeks)) {
    if (w %in% births) {
      live[[length(live) + 1]] <- new_lineage(length(live) + 1, w)
    }

    if (w %in% offshoots) {
      d <- live[[sample(length(live), 1)]]
      d$name <- lineage_name(length(live) + 1)
      d$born <- w
      d$share <- stats::rgamma(1, 4)
      for (s in seq_len(offshoot_items)) d <- swap_item(d)
      live[[length(live) + 1]] <- d
    }

    # A lineage doesn't drift in the week it is born.
    for (k in seq_along(live)) {
      drifts <- w > live[[k]]$born && stats::runif(1) < drift
      forced <- if (!is.null(flux_week) && w == flux_week) flux_items else 0
      for (s in seq_len(drifts + forced)) live[[k]] <- swap_item(live[[k]])
    }

    # New lineages ramp up over their first two weeks.
    share <- vapply(live, function(d) d$share * min(1, (w - d$born + 1) / 2), 0)

    for (q in seq_len(obs_per_week)) {
      k <- sample(length(live), 1, prob = share)
      d <- live[[k]]
      id <- id + 1

      core <- move_copies(core_counts, stats::rpois(1, 1.5))
      secondary <- move_copies(secondary_counts, stats::rpois(1, 1))

      item <- c(d$core, d$low, d$secondary)
      count <- c(core, low_counts, secondary)
      part <- rep(c("primary", "secondary"), c(19, 7))
      keep <- count > 0

      # A lineage in its first week has no name yet (except at the very start).
      r <- stats::runif(1)
      label <- if (r < unlabelled || (d$born == w && w > 1)) {
        NA_character_
      } else if (r < unlabelled + mislabelled) {
        live[[sample(length(live), 1)]]$name
      } else {
        d$name
      }

      obs_id <- sprintf("O%05d", id)
      rows[[id]] <- data.frame(
        obs = obs_id,
        item = item[keep],
        count = count[keep],
        part = part[keep],
        stringsAsFactors = FALSE
      )
      info[[id]] <- data.frame(
        obs = obs_id,
        date = start + (w - 1) * 7 + sample(0:6, 1),
        label = label,
        lineage = d$name,
        stringsAsFactors = FALSE
      )
    }
  }

  list(
    data = do.call(rbind, rows),
    info = do.call(rbind, info),
    item_weights = stats::setNames(rep(0.3, length(low_pool)), low_pool),
    part_weights = c(secondary = 0.55),
    flux_date = if (is.null(flux_week)) NULL else start + (flux_week - 1) * 7
  )
}
