# Small multiples of the biggest doctrine lineages' weekly share of fleet kills.
# Usage: Rscript plot_doctrines.R OUTPREFIX FIT.rds names.csv OUT.png [n] [model name]
# Each panel is titled by the lineage's top signature hulls and its main alliance.
library(lineagedp)
args <- commandArgs(TRUE)
nm <- args[1]
fit <- readRDS(args[2])
nmap <- read.csv(args[3], colClasses = "character")
out <- args[4]
n_top <- if (length(args) > 4) as.integer(args[5]) else 12
model <- if (length(args) > 5) args[6] else "lineageDP"

d <- read.csv(paste0(nm, "_items.csv"))
d$obs <- as.character(d$obs)
info <- read.csv(paste0(nm, "_info.csv"), colClasses = c(label = "character"))
info$obs <- as.character(info$obs)
alliance <- function(x) ifelse(x %in% nmap$id, nmap$name[match(x, nmap$id)], x)

shares <- as.matrix(lineage_shares(fit))
top <- colnames(shares)[order(-colSums(shares))[seq_len(n_top)]]
weeks <- as.Date(rownames(shares))
sig <- signature_items(fit, d[d$part == "ship", ], top = 3)

panel <- lapply(top, function(l) {
  o <- fit$obs$obs[fit$obs$lineage == l]
  lab <- sort(table(info$label[match(o, info$obs)]), decreasing = TRUE)[1]
  list(
    title = paste(sig$item[sig$lineage == l], collapse = ", "),
    sub = sprintf(
      "%s %.0f%% | %s kills | median gang %g",
      alliance(names(lab)), 100 * lab / length(o), format(length(o), big.mark = ","),
      median(info$n_attackers[match(o, info$obs)])
    )
  )
})

# Also write the plotted numbers, as the chart's table view.
tab <- data.frame(week = rep(weeks, length(top)), lineage = rep(top, each = length(weeks)),
                  hulls = rep(vapply(panel, `[[`, "", "title"), each = length(weeks)),
                  share = round(as.vector(shares[, top]), 4))
write.csv(tab, sub("\\.png$", ".csv", out), row.names = FALSE)

blue <- "#257de0"
ink <- "#191919"
ink2 <- "#666666"
grid <- "#e6e6e6"
ymax <- ceiling(max(shares[, top]) * 100) / 100
ncol <- 3
nrow <- ceiling(n_top / ncol)
png(out, width = 1500, height = 330 * nrow + 160, res = 120, type = "cairo")
par(mfrow = c(nrow, ncol), oma = c(2.5, 3, 5, 1), mar = c(1.6, 1.4, 3.2, 1), family = "sans",
    col.axis = ink2, fg = ink2, las = 1, cex.axis = 0.8)
ticks <- seq(0, ymax, by = 0.01)
months <- seq(as.Date(format(min(weeks), "%Y-%m-01")), max(weeks), by = "month")
for (i in seq_along(top)) {
  y <- shares[, top[i]]
  plot(weeks, y, type = "n", ylim = c(0, ymax), axes = FALSE, xlab = "", ylab = "")
  abline(h = ticks, col = grid, lwd = 1)
  polygon(c(weeks, rev(weeks)), c(y, rep(0, length(y))), col = adjustcolor(blue, 0.15), border = NA)
  lines(weeks, y, col = blue, lwd = 2)
  axis(2, at = ticks, labels = if (i %% ncol == 1) paste0(ticks * 100, "%") else FALSE, lwd = 0, line = -0.6)
  axis(1, at = months, labels = if (i > n_top - ncol) format(months, "%b") else FALSE, lwd = 0, line = -0.9)
  mtext(panel[[i]]$title, side = 3, line = 1.4, adj = 0, cex = 0.78, font = 2, col = ink)
  mtext(panel[[i]]$sub, side = 3, line = 0.4, adj = 0, cex = 0.62, col = ink2)
}
mtext("EVE Online fleet doctrines: weekly share of kills by gangs of 10+ pilots", side = 3, line = 2.6,
      outer = TRUE, adj = 0, cex = 1.05, font = 2, col = ink)
mtext(sprintf("The %d biggest %s lineages, Jun 15 to Dec 13 2026 (%s kills). Panels titled by signature hulls and main alliance.",
              n_top, model, format(nrow(info), big.mark = ",")), side = 3, line = 1, outer = TRUE, adj = 0, cex = 0.75, col = ink2)
invisible(dev.off())
