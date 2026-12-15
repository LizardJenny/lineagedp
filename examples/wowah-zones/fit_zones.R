# Fit lineagedp to endgame zone mixes and check detected flux weeks against the patch calendar.
# Usage: Rscript fit_zones.R OUTPREFIX
library(lineagedp)
nm <- commandArgs(TRUE)[1]
d <- read.csv(paste0(nm, "_items.csv"))
info <- read.csv(paste0(nm, "_info.csv"))
date <- setNames(as.Date(info$date), info$obs)
fit <- lineage_fit(d, date = date, flux_detect = 0.05, alpha = 1, beta = 0.1, carry = 1000,
                   origin = as.Date("2006-01-02"), sweeps = 15)
saveRDS(fit, paste0(nm, "_fit.rds"))
print(fit)

patches <- as.Date(c("The Burning Crusade" = "2007-01-16", "2.4 Fury of the Sunwell" = "2008-03-25",
                     "3.0.2 pre-expansion" = "2008-10-14", "Wrath of the Lich King" = "2008-11-13"))
sl <- fit$slices
cat("\nWeeks the fit flags as flux (flux_p > 0.5):\n")
print(sl[sl$flux_p > 0.5, intersect(names(sl), c("slice", "start", "n", "flux_p", "flux_lbf"))])
cat("\nPatch dates:\n"); print(patches)

L <- lineages(fit, min_n = 500)
print(L)
sig <- signature_items(fit, d, top = 6)
for (l in L$lineage) cat("\nLineage", l, ":", paste(sig$item[sig$lineage == l], collapse = " | "), "\n")
ev <- lineage_events(fit)
print(ev[ev$event %in% c("birth", "death", "split", "merge") & ev$lineage %in% L$lineage, ])
