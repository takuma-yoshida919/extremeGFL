## Every figure and table of the application, from the fit with both the graph
## and the lambda range fixed in advance (app_final.R).
##
## Not regenerated, because they do not involve the estimator: Figure 3 (site
## locations), SupFigure 7 (threshold selection), SupFigure 8 (thresholds),
## SupFigure 9 (tail dependence maps).
##
## Usage: Rscript app_final_figures.R [cutoff]   (default 0.76)
## Written 2026-09-09.

args <- commandArgs(trailingOnly = TRUE)
CUT <- if (length(args) >= 1) as.numeric(args[1]) else 0.76
TAG <- sub("[.]", "_", format(CUT))

TD <- "C:/Rtmp/appff"; dir.create(TD, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(TMPDIR = TD, TMP = TD, TEMP = TD)
.libPaths(unique(c("C:/Users/Takuma/AppData/Local/R/win-library/4.6",
                   "C:/Program Files/R/R-4.6.1/library", .libPaths())))
source("app_common.R")
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(knitr); library(patchwork)
})
source("JapanMaps.R")

S <- readRDS(sprintf("app_final_%s.rds", TAG))
fit <- S$fit; tab <- S$tab; o <- S$opt
newGroup <- fit$Best$Group
gamma_cw <- gamma_ini; gamma_GFL <- fit$Best$shape
lon <- Location$longitude; lat <- Location$latitude

cw <- return_level(gamma_ini, sigma_ini)
gf <- return_level(fit$Best$shape, fit$Best$scale, newGroup)
len <- (gf$upper - gf$lower) / (cw$upper - cw$lower)

area <- c(12, 121, 209, 247, 342, 450, 688, 944)
area_name <- c("Kagoshima", "Fukuoka", "Hiroshima", "Osaka", "Nagoya", "Tokyo",
               "Sendai", "Asahikawa")
OUT <- sprintf("figures_2026-09-09/final_%s", TAG)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("cutoff %.2f, lambda %.5f (cap %.5f), K %d, largest %d\n",
            CUT, tab$lambda[o], S$cap, length(newGroup), max(lengths(newGroup))))

## -------------------------------------------------- Figure 4: shape maps ----
## Both panels share one set of breaks, so a colour means the same thing in the
## two maps. The shape parameter is nearly symmetric, so equal width is kept; the
## occupancy of the bands is printed so that the choice can be checked.
dom <- c(gamma_cw, gamma_GFL)
br_g <- seq(min(dom), max(dom), length.out = 21)
occ <- table(cut(dom, br_g, include.lowest = TRUE))
cat(sprintf("shape maps: %d of 20 bands used, the fullest holds %.0f%% of the values
",
            sum(occ > 0), 100 * max(occ) / length(dom)))
pdf(file.path(OUT, "Figure4_1.pdf"), width = 5, height = 5)
Heatmap(gamma_cw, lon, lat, dom, "Shape parameter", FALSE, breaks = br_g); dev.off()
pdf(file.path(OUT, "Figure4_2.pdf"), width = 5, height = 5)
Heatmap(gamma_GFL, lon, lat, dom, "Shape parameter", TRUE, breaks = br_g); dev.off()

## ----------------------------------- Figure 5: the groups of eight sites ----
## Colours go by group, not by city, so that two named cities in one group do
## not overwrite each other.
gid8 <- vapply(area, function(j) which(vapply(newGroup, function(x) j %in% x, TRUE)), 1L)
ug <- unique(gid8)
key_name <- vapply(ug, function(g) paste(area_name[gid8 == g], collapse = " & "), "")
output_g <- numeric(J)
for (i in seq_along(ug)) output_g[newGroup[[ug[i]]]] <- i
cat(sprintf("the eight cities fall in %d groups: %s\n",
            length(ug), paste(sprintf("%s (%d sites)", key_name,
                                      lengths(newGroup)[ug]), collapse = "; ")))
pdf(file.path(OUT, "Figure5.pdf"), width = 5, height = 5)
HeatmapCluster(output_g, lon, lat, "Grouping", key_name, TRUE)
lon_ad <- 3 * c(-0.5, 0, -0.1, 0, 0.2, 0.6, 1.1, -1.2)
lat_ad <- 3 * c(-0.2, 1.2, 0.5, -0.7, -0.6, -0.7, 0, 0)
text(lon[area] + lon_ad, lat[area] + lat_ad, area_name, xpd = TRUE)
arrows(lon[area] + lon_ad + c(-0.2, -0.2, 0, 0, 0, 0, -0.8, 1.5),
       lat[area] + lat_ad + c(0.2, -0.2, -0.2, 0.2, 0.2, 0.2, -0.1, 0),
       lon[area], lat[area] + c(0, 0, 0, -0.2, 0, 0, 0, 0), lwd = 2, length = 0.1)
dev.off()

## SupFigure 10 of the earlier version - BIC against lambda and against K - is
## not produced. On this data the criterion is monotone up to the cap that the
## screening imposes, so the curve carries no information: the selected point is
## simply the right-hand end, which was fixed in advance rather than found. What
## the reader needs instead is why the cap sits where it does, and that is the
## left panel below.

## ------------- SupFigure 10: what the screening does, and the group sizes ----
p3 <- ggplot(tab, aes(x = lambda)) +
  geom_line(aes(y = 100 * w0, colour = "weight 0")) +
  geom_line(aes(y = 100 * w1, colour = "weight 1")) + scale_x_log10() +
  geom_vline(xintercept = S$cap, linetype = 2, colour = "red") +
  annotate("text", x = S$cap, y = 50, label = "max(d)/a", hjust = 1.1, colour = "red") +
  labs(x = expression(lambda~"(log scale)"), y = "share of edges (%)", colour = NULL,
       title = "The SCAD screening along the path") +
  theme_bw(base_size = 14) + theme(legend.position = "bottom")
p4 <- ggplot(data.frame(size = lengths(newGroup)[lengths(newGroup) > 1]), aes(x = size)) +
  geom_histogram(binwidth = 1) +
  labs(x = "Size of a group (groups of one omitted)", y = "Count",
       title = "Sizes of the selected groups") + theme_bw(base_size = 14)
pdf(file.path(OUT, "SupFigure10.pdf"), width = 13, height = 5.5)
print(p3 | p4); dev.off()

## --------------------------------------- SupFigure 12: return level maps ----
## The return level is strongly skewed - the largest site is four times the 99th
## percentile - so equal-width bands leave most of the country in one colour. The
## bands are quantiles of the two panels pooled, which gives each band the same
## number of sites and keeps the panels comparable.
domr <- c(cw$RL, gf$RL)
br_r <- unique(quantile(domr, seq(0, 1, length.out = 21)))
occ_eq <- table(cut(domr, seq(min(domr), max(domr), length.out = 21), include.lowest = TRUE))
cat(sprintf("return level maps: equal width would use %d of 20 bands, the fullest holding %.0f%%
",
            sum(occ_eq > 0), 100 * max(occ_eq) / length(domr)))
cat(sprintf("  quantile breaks (mm): %s ... %s
",
            paste(round(br_r[1:5]), collapse = " "),
            paste(round(br_r[(length(br_r)-2):length(br_r)]), collapse = " ")))
pdf(file.path(OUT, "SupFigure11_1.pdf"), width = 5, height = 5)
Heatmap(cw$RL, lon, lat, domr, "50-year Return Level (mm)", FALSE,
        breaks = br_r, digits = 0, open_top = TRUE); dev.off()
pdf(file.path(OUT, "SupFigure11_2.pdf"), width = 5, height = 5)
Heatmap(gf$RL, lon, lat, domr, "50-year Return Level (mm)", TRUE,
        breaks = br_r, digits = 0, open_top = TRUE); dev.off()

## ------------------------------------------------------ SupFigure 13, 14 ----
pdf(file.path(OUT, "SupFigure12.pdf"), width = 5, height = 5)
Heatmap_diff(gamma_cw, gamma_GFL, lon, lat, "Difference"); dev.off()
ord <- order(lengths(newGroup), decreasing = TRUE)
outmark <- numeric(J)
outmark[newGroup[[ord[1]]]] <- 1; outmark[newGroup[[ord[2]]]] <- 2
## mesh = "grey70": with 996 Voronoi cells a black mesh competes with the two
## coloured regions, and leaving it out hides that one cell is one site.
pdf(file.path(OUT, "SupFigure13.pdf"), width = 5, height = 5)
HeatmapMark(outmark, lon, lat, "Group", TRUE, mesh = "grey70"); dev.off()

## ------------------------------------------------------------- Table 1 ----
tb <- data.frame(site = area_name,
                 shape_cw = round(gamma_cw[area], 3),
                 rl_cw = round(cw$RL[area], 2),
                 CI_1 = sprintf("(%.2f, %.2f)", cw$lower[area], cw$upper[area]),
                 shape_GFL = round(gamma_GFL[area], 3),
                 rl_GFL = round(gf$RL[area], 2),
                 CI_2 = sprintf("(%.2f, %.2f)", gf$lower[area], gf$upper[area]),
                 GS = gf$size[area], neff = round(gf$neff[area]))
writeLines(kable(tb, format = "latex", booktabs = TRUE, digits = 3),
           file.path(OUT, "Table1.tex"))
print(tb, row.names = FALSE)

sz <- lengths(newGroup)
cat(sprintf("\ngroups %d: of one %d (%.0f%% of sites), 2-9 %d, 10-49 %d, 50+ %d; largest %d\n",
            length(sz), sum(sz == 1), 100 * sum(sz == 1) / J,
            sum(sz >= 2 & sz <= 9), sum(sz >= 10 & sz <= 49), sum(sz >= 50), max(sz)))
cat(sprintf("shape range %.3f to %.3f (cluster-wise %.3f to %.3f); mean |shift| %.4f\n",
            min(gamma_GFL), max(gamma_GFL), min(gamma_cw), max(gamma_cw),
            mean(abs(gamma_GFL - gamma_cw))))
cat(sprintf("sites whose shape moved by more than 0.05: %d; more than 0.1: %d\n",
            sum(abs(gamma_GFL - gamma_cw) > 0.05), sum(abs(gamma_GFL - gamma_cw) > 0.1)))
cat(sprintf("mean |change in the 50-year level| %.1f mm\n", mean(abs(gf$RL - cw$RL))))
cat(sprintf("interval: mean ratio %.3f, median %.3f, min %.3f; shorter %d, wider %d, unchanged %d\n",
            mean(len), median(len), min(len), sum(len < 0.999), sum(len > 1.001),
            sum(abs(len - 1) <= 0.001)))
big <- sz > 1
infl <- vapply(newGroup[big], function(A)
  (n0 * length(A)) / gpd_sandwich_group(Dat, A, fit$Best$shape[A][1],
                                        fit$Best$scale[A])$n_eff, 1)
cat(sprintf("dependence inflation n_A/n_A_eff over groups of size>1: median %.2f, max %.2f\n",
            median(infl), max(infl)))
A1 <- newGroup[[ord[1]]]
cat(sprintf("largest group: %d sites, lat %.1f-%.1f lon %.1f-%.1f, shape %+.3f, n_eff %.0f (nominal %d)\n",
            length(A1), min(lat[A1]), max(lat[A1]), min(lon[A1]), max(lon[A1]),
            gamma_GFL[A1][1], gf$neff[A1][1], n0 * length(A1)))
cat(sprintf("files written to %s\n", OUT))
