# Tune a baseline (default the RCRP) for the gang data on a weekly sample of kills, scored on held-out weeks and seed agreement.
# Usage: Rscript tune_gangs_baseline.R OUTPREFIX [per_week] [configs] [method]
#   method: rcrp (default), static or weekly. Uses lineage_tune()'s default space for baselines.
library(lineagedp)
args <- commandArgs(TRUE)
nm <- args[1]
per_week <- if (length(args) > 1) as.integer(args[2]) else 1500
n_conf <- if (length(args) > 2) as.integer(args[3]) else 16
method <- if (length(args) > 3) args[4] else "rcrp"
d <- read.csv(paste0(nm, "_items.csv"))
d$obs <- as.character(d$obs)
info <- read.csv(paste0(nm, "_info.csv"), colClasses = c(label = "character"))
info$obs <- as.character(info$obs)

set.seed(1)
week <- as.integer(as.Date(info$date) - min(as.Date(info$date))) %/% 7
keep <- unlist(lapply(split(seq_len(nrow(info)), week), function(i) i[sample.int(length(i), min(length(i), per_week))]))
info <- info[sort(keep), ]
d <- d[d$obs %in% info$obs, ]
date <- setNames(as.Date(info$date), info$obs)
label <- setNames(info$label, info$obs)
cat(nrow(info), "kills in the sample\n")

t0 <- Sys.time()
tu <- lineage_tune(
  d, date = date, label = label, origin = min(date),
  part_weights = c(weapon = 0.5),
  model = "baseline", method = method,
  n = n_conf, seeds = 1:2, cores = parallel::detectCores(), holdout = 0.2
)
cat("tuning took", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
saveRDS(tu, paste0(nm, "_", method, "_tune.rds"))
print(summary(tu))
