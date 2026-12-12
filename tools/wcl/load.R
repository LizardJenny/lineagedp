# Read a converted Warcraft Logs pull into lineage_fit() inputs.
#
#   source("tools/wcl/load.R")
#   wcl <- wcl_read("wcl-data", spec = "Mage-Frost")
#   fit <- lineage_fit(wcl$data, date = wcl$date, label = wcl$label,
#                      item_weights = wcl$item_weights, part_weights = wcl$part_weights)
#
# `spec` keeps one spec (labels look like "Mage-Frost"); fitting one spec at a time is the natural
# unit, since builds only switch within a spec. `common` and `common_weight` downweight items that
# nearly every kept observation has (default: held by 90% or more, weight 0.2), the way lands are
# downweighted for decklists. `part_weights` defaults to counting gems and enchants half.

wcl_read <- function(dir, spec = NULL, encounter = NULL, common = 0.9, common_weight = 0.2,
                     part_weights = c(talents = 1, gear = 1, enchants = 0.5, gems = 0.5)) {
  obs <- utils::read.csv(file.path(dir, "obs.csv"), stringsAsFactors = FALSE)
  items <- utils::read.csv(file.path(dir, "items.csv"), stringsAsFactors = FALSE)
  if (!is.null(spec)) obs <- obs[obs$label %in% spec, , drop = FALSE]
  if (!is.null(encounter)) obs <- obs[obs$encounter %in% encounter, , drop = FALSE]
  obs <- obs[obs$date != "", , drop = FALSE]
  items <- items[items$obs %in% obs$obs, , drop = FALSE]

  share <- tapply(items$obs, items$item, function(o) length(unique(o))) / nrow(obs)
  common_items <- names(share)[share >= common]
  item_weights <- stats::setNames(rep(common_weight, length(common_items)), common_items)

  list(
    data = items,
    date = stats::setNames(as.Date(obs$date), obs$obs),
    label = stats::setNames(obs$label, obs$obs),
    item_weights = item_weights,
    part_weights = part_weights,
    obs = obs
  )
}
