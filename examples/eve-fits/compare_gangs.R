# Head-to-head: lineageDP against the RCRP baseline on a weekly sample of the gang data,
# each tuned with the same budget, seeds and held-out kills (tune_compare()).
# Usage: Rscript compare_gangs.R OUTPREFIX [per_week] [configs]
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
cmp <- tune_compare(
  d, date, label, origin = min(date), part_weights = c(weapon = 0.5),
  methods = c("fit", "rcrp"), n = n_conf, seeds = 1:2,
  cores = parallel::detectCores(), holdout = 0.2
)
cat("comparison took", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
saveRDS(cmp, paste0(nm, "_compare.rds"))
print(cmp)
cat("\nBest settings per method:\n"); print(cmp$best)
cat("\nDefault settings per method:\n"); print(cmp$current)
cat("\nPaired against lineageDP, seed by seed:\n"); print(cmp$paired)
