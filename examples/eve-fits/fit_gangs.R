# Fit lineagedp to attacking gangs (ships and weapons per kill), labelled by the gang's main alliance.
# flux_detect stays off: on this data the flux switch fires in nearly every week whatever the carry (see README).
# Usage: Rscript fit_gangs.R OUTPREFIX [names.csv] [tune.rds]
#   names.csv (id,name) turns alliance ids into names in the output.
#   tune.rds (from tune_gangs.R) supplies the settings; without it, the Ishtar settings are used.
library(lineagedp)
args <- commandArgs(TRUE)
nm <- args[1]
d <- read.csv(paste0(nm, "_items.csv"))
d$obs <- as.character(d$obs)
info <- read.csv(paste0(nm, "_info.csv"), colClasses = c(label = "character"))
info$obs <- as.character(info$obs)
date <- setNames(as.Date(info$date), info$obs)
label <- setNames(info$label, info$obs)

settings <- list(part_weights = c(weapon = 0.5), alpha = 0.54, beta = 0.13, carry = 1200)
tag <- ""
if (length(args) > 2) {
  rec <- summary(readRDS(args[3]))$recommended
  settings <- rec[setdiff(names(rec), c("origin", "flux_detect"))]
  tag <- "_tuned"
}
print(settings)
rds <- paste0(nm, tag, "_fit.rds")
if (file.exists(rds)) fit <- readRDS(rds) else {
t0 <- Sys.time()
# Weapons get half weight: the hull says more about the doctrine than the weapon that landed a hit.
fit <- do.call(lineage_fit, c(list(d, date = date, label = label, origin = min(date)), settings))
cat("fit took", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
saveRDS(fit, rds)
}
print(fit)

alliance <- function(x) x
if (length(args) > 1 && nzchar(args[2])) {
  nmap <- read.csv(args[2], colClasses = "character")
  alliance <- function(x) ifelse(x %in% nmap$id, nmap$name[match(x, nmap$id)], x)
}

shares <- as.matrix(lineage_shares(fit))
top <- colnames(shares)[order(-colSums(shares))[1:12]]
cat("\nWeekly share of the 12 biggest lineages:\n")
print(round(shares[, top], 2))
sig <- signature_items(fit, d, top = 6)
for (l in top) {
  o <- fit$obs$obs[fit$obs$lineage == l]
  lab <- sort(table(label[o]), decreasing = TRUE)[1:3]
  cat(sprintf(
    "\nLineage %s: %d kills, median gang %g | main alliances: %s\n  %s\n", l, length(o),
    median(info$n_attackers[match(o, info$obs)]),
    paste(sprintf("%s %.0f%%", alliance(names(lab)), 100 * lab / length(o)), collapse = ", "),
    paste(sig$item[sig$lineage == l], collapse = " | ")
  ))
}
ev <- lineage_events(fit)
print(ev[ev$lineage %in% top & ev$event %in% c("birth", "death", "split", "merge"), ])
