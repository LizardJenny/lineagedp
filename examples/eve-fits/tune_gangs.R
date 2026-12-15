# Tune the gang fit on a weekly sample of kills, scored on held-out weeks and seed agreement.
# Usage: Rscript tune_gangs.R OUTPREFIX [per_week] [configs]
library(lineagedp)
args <- commandArgs(TRUE)
nm <- args[1]
per_week <- if (length(args) > 1) as.integer(args[2]) else 1500
n_conf <- if (length(args) > 2) as.integer(args[3]) else 16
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
  part_weights = c(weapon = 0.5), flux_detect = 0.1,
  space = list(
    alpha = tune_range(0.1, 5, log = TRUE),
    beta = tune_range(0.01, 1, log = TRUE),
    carry = tune_range(100, 3000, log = TRUE),
    half_life = tune_range(3, 30, log = TRUE)
  ),
  n = n_conf, seeds = 1:2, cores = parallel::detectCores(), holdout = 0.2
)
cat("tuning took", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
saveRDS(tu, paste0(nm, "_tune.rds"))
print(summary(tu))
