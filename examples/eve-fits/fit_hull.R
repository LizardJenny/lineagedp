# Fit lineagedp to one hull's fittings and print what each lineage is.
# Usage: Rscript fit_hull.R OUTPREFIX [tune]
#   With "tune", first tunes alpha, beta and carry on held-out weeks.
library(lineagedp)
args <- commandArgs(TRUE)
nm <- args[1]
d <- read.csv(paste0(nm, "_items.csv"))
d$obs <- as.character(d$obs)
info <- read.csv(paste0(nm, "_info.csv"))
info$obs <- as.character(info$killmail_id)
date <- setNames(as.Date(info$date), info$obs)
origin <- min(date)

settings <- list(alpha = 0.54, beta = 0.13, carry = 1200) # tuned on Ishtar fits, Jun-Dec 2026
if (length(args) > 1 && args[2] == "tune") {
  tu <- lineage_tune(
    d, date = date, origin = origin,
    space = list(
      alpha = tune_range(0.3, 5, log = TRUE),
      beta = tune_range(0.01, 0.5, log = TRUE),
      carry = tune_range(100, 2000, log = TRUE)
    ),
    n = 12, seeds = 1:2, cores = parallel::detectCores(), holdout = 0.2
  )
  print(summary(tu))
  settings <- summary(tu)$recommended[c("alpha", "beta", "carry")]
}

fit <- do.call(lineage_fit, c(list(d, date = date, origin = origin, flux_detect = 0.1), settings))
saveRDS(fit, paste0(nm, "_fit.rds"))
print(fit)

shares <- as.matrix(lineage_shares(fit))
top <- colnames(shares)[order(-colSums(shares))[1:8]]
cat("\nWeekly share of the 8 biggest lineages:\n")
print(round(shares[, top], 2))

sig <- signature_items(fit, d, top = 7)
ix <- match(fit$obs$obs, info$obs)
for (l in top) {
  o <- fit$obs$lineage == l
  sp <- table(factor(info$space[ix][o], c("highsec", "lowsec", "nullsec", "wormhole")))
  cat(sprintf(
    "\nLineage %s: %d fits | %s | median attackers %g\n  %s\n", l, sum(o),
    paste(names(sp), round(sp / sum(sp), 2), collapse = " "),
    median(info$n_attackers[ix][o]),
    paste(sig$item[sig$lineage == l], collapse = " | ")
  ))
}
