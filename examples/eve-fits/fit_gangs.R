# Fit lineagedp to attacking gangs (ships and weapons per kill), labelled by the gang's main alliance.
# Usage: Rscript fit_gangs.R OUTPREFIX [names.csv]
#   names.csv (id,name) turns alliance ids into names in the output.
library(lineagedp)
args <- commandArgs(TRUE)
nm <- args[1]
d <- read.csv(paste0(nm, "_items.csv"))
d$obs <- as.character(d$obs)
info <- read.csv(paste0(nm, "_info.csv"), colClasses = c(label = "character"))
info$obs <- as.character(info$obs)
date <- setNames(as.Date(info$date), info$obs)
label <- setNames(info$label, info$obs)

rds <- paste0(nm, "_fit.rds")
if (file.exists(rds)) fit <- readRDS(rds) else {
t0 <- Sys.time()
fit <- lineage_fit(
  d, date = date, label = label, origin = min(date),
  part_weights = c(weapon = 0.5), # the hull says more about the doctrine than the weapon that landed a hit
  alpha = 0.54, beta = 0.13, carry = 1200, flux_detect = 0.1
)
cat("fit took", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
saveRDS(fit, rds)
}
print(fit)

alliance <- function(x) x
if (length(args) > 1) {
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
