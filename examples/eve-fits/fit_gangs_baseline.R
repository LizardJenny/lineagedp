# Fit a tuned baseline (from tune_gangs_baseline.R) to all the gang data.
# Usage: Rscript fit_gangs_baseline.R OUTPREFIX TUNE.rds
library(lineagedp)
args <- commandArgs(TRUE)
nm <- args[1]
d <- read.csv(paste0(nm, "_items.csv"))
d$obs <- as.character(d$obs)
info <- read.csv(paste0(nm, "_info.csv"), colClasses = c(label = "character"))
info$obs <- as.character(info$obs)
date <- setNames(as.Date(info$date), info$obs)
label <- setNames(info$label, info$obs)
rec <- summary(readRDS(args[2]))$recommended
rec <- rec[setdiff(names(rec), "origin")]
print(rec)
t0 <- Sys.time()
fit <- do.call(lineage_baseline, c(list(d, date = date, label = label, origin = min(date)), rec))
cat("fit took", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
saveRDS(fit, paste0(nm, "_", rec$method, "_fit.rds"))
print(fit)
