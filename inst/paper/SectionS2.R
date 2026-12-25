# ----------
## Paper: Structural grouping of extreme value models via graph fused lasso
## Topic: Application in Section S2 of the Supplementary file
## Objective: The threshold choice, the graph, the sensitivity of the analysis to
##            the cut-off, and the maps of the fitted shape and return level
## Results:
# 1. SupFigure7.pdf   (S2.1) the choice of k, and the mean residual life plots
# 2. SupFigure8.pdf   (S2.2) the thresholds
# 3. SupFigure9_1.pdf, SupFigure9_2.pdf  (S2.3) tail dependence from two sites
# 4. TabSupCutoff.tex (S2.4) the cut-off and what it implies
# 5. SupFigure10.pdf  (S2.5) the SCAD screening along the path, and group sizes
# 6. SupFigure11_1.pdf, SupFigure11_2.pdf  (S2.5) the 50-year return level
# 7. SupFigure12.pdf  (S2.5) the shift in the shape parameter
# 8. SupFigure13.pdf  (S2.6) the homogeneity graph
##R version: R version 4.6.1
##R tools version: Rtools4.5
##----------
##
## This replaces the version that carried its own copy of the estimator. The
## estimator now comes from ../Simulation through Section6.R, so this file holds
## only what the supplement adds to Section 6.
##
## Three things are no longer produced, and the supplement no longer contains
## them.
##
##  * BIC against the cut-off (the right panel of the old SupFigure 10).
##    Comparing graphs by BIC leaves the complexity of the candidate set out of
##    the criterion: a denser graph offers strictly more partitions, and nothing
##    in -2l + d log n pays for that. Left to the criterion the cut-off falls
##    until every site is one group, so the curve says nothing about which
##    cut-off is right. Table TabSupCutoff reports what each cut-off implies
##    instead, and the choice is a modelling decision.
##  * BIC against the number of groups (the left panel of the old SupFigure 11).
##    On this data the criterion is monotone up to the cap that the screening
##    imposes, so the curve only shows that the selected point is the right-hand
##    end -- which was fixed in advance rather than found.
##  * The old SupFigure 10 left panel, the number of edges against the cut-off.
##    The edge count is now the second column of TabSupCutoff.
##
## SupFigure11 is the figure that took their place: what the screening actually
## does along the path, and the sizes of the groups it selects.
##
## SupplementSection2 has the following arguments.
# cutoffs:      the cut-offs of Table TabSupCutoff. Each row is a complete
#               analysis, so this is six fits.
# main_cutoff:  the cut-off of Section 6, whose fit the maps are drawn from.
# refit:        FALSE reuses app_final_<cut>.rds where it exists (each is one
#               100-point path over lambda, so refitting all six is slow).
# delta_homog:  an edge of the homogeneity graph of S2.6 joins two sites whose
#               pilot shape estimates are within this.
# dep_diag:     what goes in a site's own cell in the maps of S2.3, which also
#               sets the top of the colour scale shared by the two panels.
# The rest are as in Section6.R.
##----------

source("Section6.R")          # the estimator, and ApplicationSection6
source("JapanMaps.R")
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(knitr)
})


SupplementSection2 <- function(cutoffs = c(0.70, 0.72, 0.74, 0.76, 0.78, 0.80),
                               main_cutoff = 0.76, lambda_num = 100,
                               scad_a = 3.7, n0 = 116, level = 0.95,
                               years = 50, days_per_year = 153,
                               delta_homog = 0.005, k_min = 60, k_max = 200,
                               mrl_k_min = 30, mrl_k_max = 500, dep_diag = 0.81,
                               out = ".", refit = FALSE)
{
Data <- read.csv(file.path(APP, "dataset.csv"), header = TRUE, fileEncoding = "shift_jis")
Location <- read.csv(file.path(APP, "location.csv"), header = TRUE, fileEncoding = "shift_jis")
TailDep <- read.csv(file.path(APP, "TailDep.csv"), header = TRUE)
J <- ncol(Data)
lat <- Location$latitude; lon <- Location$longitude
dir.create(out, showWarnings = FALSE, recursive = TRUE)

## the exceedances, exactly as Section 6 takes them
dat <- extremeGFL_data(Data, k = rep(n0, J))
marginal <- gpd_cluster(dat$X)
gamma_ini <- marginal[, 1]
sigma_ini <- marginal[, 4]
tau <- 1 / (days_per_year * years)

area <- c(12, 121, 209, 247, 342, 450, 688, 944)
area_name <- c("Kagoshima", "Fukuoka", "Hiroshima", "Osaka", "Nagoya", "Tokyo",
               "Sendai", "Asahikawa")

## ======================================================== S2.1: the threshold
## Neither panel involves the grouping: the threshold is chosen by a prior
## analysis and this section only shows that k = 116 sits on a stable stretch.
## The full series of each site is needed here, not just the exceedances.
DataList <- lapply(seq_len(J), function(j) sort(na.omit(Data[, j]), decreasing = TRUE))

k_sens <- gpd_cluster_opt(DataList, k_min = k_min, k_max = k_max)
## the old copy of gpd_fit.cpp in this folder called this field sensitivity2;
## the current one calls it sensitivity, a (k_max-k_min) x 2 matrix of k and loss
qq <- as.data.frame(k_sens$sensitivity)
colnames(qq) <- c("k", "loss")

big <- theme(plot.title = element_text(size = 25, face = "bold"),
             axis.title = element_text(size = 20),
             axis.text = element_text(size = 14),
             legend.title = element_text(size = 20),
             legend.text = element_text(size = 14))

g_sens <- ggplot(qq) + geom_line(aes(x = k, y = loss)) +
  geom_vline(xintercept = n0, linetype = "dashed", color = "red") +
  theme_bw() +
  labs(x = "Number of exceedances", y = "Loss", title = "Sensitivity of k") + big

## the mean residual life plot of each named site
mrl_one <- function(x) {
  kk <- seq_len(mrl_k_max - mrl_k_min)
  m <- vapply(kk, function(k) {
    e <- x[1:(k + mrl_k_min)] - x[k + mrl_k_min]
    c(x[k + mrl_k_min], mean(e), sd(e) / sqrt(k + mrl_k_min))
  }, numeric(3))
  data.frame(Threshold = m[1, ], mrl = m[2, ],
             lower = m[2, ] - qnorm(1 - (1 - level) / 2) * m[3, ],
             upper = m[2, ] + qnorm(1 - (1 - level) / 2) * m[3, ])
}
## x[n0 + 1] is the threshold used in the fit. It is taken from the sorted series
## and not from df, whose rows start at rank mrl_k_min + 1.
mrl_plot <- function(x, site) {
  df <- mrl_one(x)
  ggplot(df) + geom_line(aes(x = Threshold, y = mrl)) +
    geom_line(aes(x = Threshold, y = lower), linetype = "dashed") +
    geom_line(aes(x = Threshold, y = upper), linetype = "dashed") +
    geom_vline(xintercept = x[n0 + 1], col = 2) +
    theme_bw() + labs(x = "Threshold", y = "MRL", title = site) + big
}
mrl_plots <- Map(mrl_plot, DataList[area], area_name)

pdf(file.path(out, "SupFigure7.pdf"), width = 15, height = 10)
print(wrap_plots(c(list(g_sens), mrl_plots), ncol = 3, nrow = 3))
dev.off()
cat(sprintf("SupFigure7: k on [%d, %d], loss at k = %d is %.4f\n",
            k_min, k_max, n0, qq$loss[which.min(abs(qq$k - n0))]))

## ======================================================== S2.2: the thresholds
pdf(file.path(out, "SupFigure8.pdf"), width = 5, height = 5)
Heatmap(dat$threshold, lon, lat, dat$threshold, "Threshold", Legend = TRUE)
dev.off()
cat(sprintf("SupFigure8: threshold %.1f to %.1f mm (median %.1f)\n",
            min(dat$threshold), max(dat$threshold), median(dat$threshold)))

## ==================================================== S2.3: the tail dependence
## The matrix holds one row per unordered pair, so a site's own row is assembled
## from both columns; the earlier version relied on the rows of that assembly
## coming out in site order, which they do, but the index is written out here.
##
## dep_diag goes in the site's own cell, which has no tail dependence with
## itself. Its value also sets the top of the colour scale, and it is the same in
## both panels so that a colour means the same in each: Kagoshima's largest tail
## dependence is 0.78 and Sendai's is 0.84, so neither panel's own maximum would
## serve. 0.81 is the value the published figures use.
dep_of <- function(place) {
  a <- TailDep[TailDep[[2]] == place, ]
  b <- TailDep[TailDep[[1]] == place, c(2, 1, 3)]
  colnames(b) <- colnames(a)
  d <- rbind(a, b)
  v <- numeric(J); v[d[[1]]] <- d[[3]]; v[place] <- dep_diag
  v
}
for (i in 1:2) {
  place <- c(12, 688)[i]; nm <- c("Kagoshima", "Sendai")[i]
  v <- dep_of(place)
  pdf(file.path(out, sprintf("SupFigure9_%d.pdf", i)), width = 5, height = 5)
  Heatmap(v, lon, lat, v, "Asymptotic Dependence", TRUE)
  text(lon[place] + 3, lat[place], nm, pos = 4, offset = 0.5, cex = 1.5)
  arrows(lon[place] + 2.8, lat[place], lon[place], lat[place], lwd = 2, length = 0.1)
  dev.off()
  cat(sprintf("SupFigure9_%d: %s, tail dependence %.4f to %.4f over the other %d sites\n",
              i, nm, min(v[-place]), max(v[-place]), J - 1))
}

## ============================================== the fits, one per cut-off
## Each row of the table is a complete analysis. ApplicationSection6 is the only
## place a fit is produced, so nothing here can drift from Section 6.
get_fit <- function(cut) {
  f <- file.path(APP, sprintf("app_final_%s.rds", sub("[.]", "_", format(cut))))
  if (!refit && file.exists(f)) {
    cat(sprintf("cut-off %.2f: reusing %s\n", cut, basename(f)))
    return(readRDS(f))
  }
  cat(sprintf("cut-off %.2f: fitting\n", cut))
  ApplicationSection6(cutoff = cut, lambda_num = lambda_num, scad_a = scad_a,
                      n0 = n0, level = level, years = years,
                      days_per_year = days_per_year)
}

cw <- extremeGFL_return_level(NULL, tau = tau, level = level,
                              shape = gamma_ini, scale = sigma_ini,
                              threshold = dat$threshold, n0 = dat$n0,
                              n = dat$n, Y = dat$Y)

## ==================================================== S2.4: TabSupCutoff
## What raising the cut-off costs and buys. A site with no edge keeps its
## cluster-wise estimate whatever lambda does, so "isolated" is the number the
## method cannot move, and the interval ratio is summarized over the sites that
## were actually placed in a group of two or more.
fits <- list()
tabS <- NULL
for (cut in cutoffs) {
  S <- get_fit(cut)
  fits[[format(cut)]] <- S
  grp <- S$fit$Best$Group; sz <- lengths(grp)
  g0 <- add_edges(make_empty_graph(n = J, directed = FALSE),
                  as.vector(t(S$em[, 1:2, drop = FALSE])))
  gf <- if (!is.null(S$gf)) S$gf else
    extremeGFL_return_level(NULL, tau = tau, level = level,
                            shape = S$fit$Best$shape, scale = S$fit$Best$scale,
                            groups = grp, threshold = dat$threshold,
                            n0 = dat$n0, n = dat$n, Y = dat$Y)
  len <- (gf$upper - gf$lower) / (cw$upper - cw$lower)
  inA <- gf$group_size > 1
  tabS <- rbind(tabS, data.frame(
    cutoff = cut, edges = nrow(S$em),
    isolated = sum(components(g0)$csize == 1),
    K = length(grp), largest = max(sz),
    ## d(lambda) of (dfeff) is the effective df of the SHAPE parameters. What
    ## the estimator reports is the total, J + d(lambda), because every cluster
    ## also carries its own scale, so J comes off here. At the left end of the
    ## path every cluster is its own group and the total is 2J.
    df_eff = round(S$tab$df_eff[S$opt] - J),
    grouped = sum(inA),
    len_med = median(len[inA]),
    len_q95 = as.numeric(quantile(len[inA], 0.95))))
}
cat("\n===== S2.4: the cut-off and what it implies =====\n")
print(tabS, digits = 4, row.names = FALSE)
writeLines(kable(tabS, format = "latex", booktabs = TRUE, digits = 2,
                 row.names = FALSE),
           file.path(out, "TabSupCutoff.tex"))
saveRDS(tabS, file.path(out, "TabSupCutoff.rds"))

## ================================================ S2.5: the selected analysis
S <- fits[[format(main_cutoff)]]
fit <- S$fit$Best; A <- S$fit$All
grp <- fit$Group; sz <- lengths(grp)
gf <- if (!is.null(S$gf)) S$gf else
  extremeGFL_return_level(NULL, tau = tau, level = level, shape = fit$shape,
                          scale = fit$scale, groups = grp,
                          threshold = dat$threshold, n0 = dat$n0,
                          n = dat$n, Y = dat$Y)
d <- S$d

## SupFigure 11, left: where the screening is still doing something. The share of
## edges at weight zero falls to nothing at lambda* = max(d)/a, which is why the
## range of lambda ends there. Right: the sizes of the selected groups.
tab <- S$tab
p_screen <- ggplot(tab, aes(x = lambda)) +
  geom_line(aes(y = 100 * w0, colour = "weight 0")) +
  geom_line(aes(y = 100 * w1, colour = "weight 1")) + scale_x_log10() +
  geom_vline(xintercept = S$cap, linetype = 2, colour = "red") +
  annotate("text", x = S$cap, y = 50, label = "max(d)/a", hjust = 1.1, colour = "red") +
  labs(x = expression(lambda ~ "(log scale)"), y = "share of edges (%)",
       colour = NULL, title = "The SCAD screening along the path") +
  theme_bw(base_size = 14) + theme(legend.position = "bottom")
p_size <- ggplot(data.frame(size = sz[sz > 1]), aes(x = size)) +
  geom_histogram(binwidth = 1) +
  labs(x = "Size of a group (groups of one omitted)", y = "Count",
       title = "Sizes of the selected groups") + theme_bw(base_size = 14)
pdf(file.path(out, "SupFigure10.pdf"), width = 13, height = 5.5)
print(p_screen | p_size); dev.off()
cat(sprintf("\nSupFigure11: at the selected lambda, %.1f%% of edges at weight 0, %.1f%% at 1\n",
            100 * tab$w0[S$opt], 100 * tab$w1[S$opt]))
cat(sprintf("  group sizes: %d pairs, %d triples, %d quadruples; largest %d\n",
            sum(sz == 2), sum(sz == 3), sum(sz == 4), max(sz)))

## SupFigure 12: the 50-year return level, cluster-wise and grouped.
## The level is strongly skewed -- the largest site is several times the 99th
## percentile -- so equal-width bands leave most of the country in one colour.
## The bands are quantiles of the two panels pooled, which gives each band the
## same number of sites and keeps the panels comparable; open_top prints the last
## label as "> x" rather than closing a band that has no upper end in practice.
domr <- c(cw$RL, gf$RL)
br_r <- unique(quantile(domr, seq(0, 1, length.out = 21)))
occ_eq <- table(cut(domr, seq(min(domr), max(domr), length.out = 21),
                    include.lowest = TRUE))
cat(sprintf("SupFigure12: equal width would use %d of 20 bands, the fullest holding %.0f%%\n",
            sum(occ_eq > 0), 100 * max(occ_eq) / length(domr)))
pdf(file.path(out, "SupFigure11_1.pdf"), width = 5, height = 5)
Heatmap(cw$RL, lon, lat, domr, "50-year Return Level (mm)", FALSE,
        breaks = br_r, digits = 0, open_top = TRUE); dev.off()
pdf(file.path(out, "SupFigure11_2.pdf"), width = 5, height = 5)
Heatmap(gf$RL, lon, lat, domr, "50-year Return Level (mm)", TRUE,
        breaks = br_r, digits = 0, open_top = TRUE); dev.off()
d_rl <- gf$RL - cw$RL
inA <- gf$group_size > 1
cat(sprintf("  the level changed by %+.1f mm on average (%.1f mm absolute); over the %d\n",
            mean(d_rl), mean(abs(d_rl)), sum(inA)))
cat(sprintf("  grouped sites it rose at %.0f%% and fell at %.0f%%, so the direction is not uniform\n",
            100 * mean(d_rl[inA] > 0), 100 * mean(d_rl[inA] < 0)))

## SupFigure 13: how far the grouping moved the shape parameter
pdf(file.path(out, "SupFigure12.pdf"), width = 5, height = 5)
Heatmap_diff(gamma_ini, fit$shape, lon, lat, "Difference"); dev.off()
cat(sprintf("SupFigure13: mean |shift| %.4f; moved by more than 0.05 at %d sites, 0.1 at %d\n",
            mean(abs(fit$shape - gamma_ini)),
            sum(abs(fit$shape - gamma_ini) > 0.05),
            sum(abs(fit$shape - gamma_ini) > 0.1)))

## ============================================ S2.6: the homogeneity graph
## An edge wherever the two pilot shape estimates are within delta. The point of
## the section is that a graph built from the estimates alone ignores space and
## follows the estimation error, so its groups span the country. The pairs are
## found by a sweep over the sorted estimates rather than by forming all J^2
## differences.
cat(sprintf("\n===== S2.6: the homogeneity graph, |pilot difference| < %.3f =====\n",
            delta_homog))
o <- order(gamma_ini); gs <- gamma_ini[o]
ii <- jj <- integer(0)
for (a in seq_len(J - 1)) {
  b <- a + 1L
  while (b <= J && gs[b] - gs[a] < delta_homog) {
    ii <- c(ii, o[a]); jj <- c(jj, o[b]); b <- b + 1L
  }
}
emH <- unique(cbind(pmin(ii, jj), pmax(ii, jj)))
gH <- add_edges(make_empty_graph(n = J, directed = FALSE), as.vector(t(emH)))
cpH <- components(gH)
kmH <- local({
  la <- lat * pi / 180; lo <- lon * pi / 180
  h <- sin((la[emH[, 2]] - la[emH[, 1]]) / 2)^2 +
    cos(la[emH[, 1]]) * cos(la[emH[, 2]]) * sin((lo[emH[, 2]] - lo[emH[, 1]]) / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(h)))
})
dH <- abs(gamma_ini[emH[, 1]] - gamma_ini[emH[, 2]])
capH <- max(dH) / scad_a
cat(sprintf("edges %d, components %d, isolated %d, largest component %d\n",
            nrow(emH), cpH$no, sum(cpH$csize == 1), max(cpH$csize)))
cat(sprintf("edge length: median %.0f km, max %.0f km (tail dependence at %.2f: median 18 km)\n",
            median(kmH), max(kmH), main_cutoff))
cat(sprintf("pilot differences on this graph: median %.4f, max %.4f; lambda cap %.5f\n",
            median(dH), max(dH), capH))

fitH <- extremeGFL_fit(dat, emH, lambda_num = lambda_num,
                       gamma = gamma_ini, sigma = sigma_ini,
                       lambda_min = capH / 1000, lambda_max = capH,
                       scad_a = scad_a)
grpH <- fitH$Group; szH <- lengths(grpH)
gfH <- extremeGFL_return_level(fitH, tau = tau, level = level)
lenH <- (gfH$upper - gfH$lower) / (cw$upper - cw$lower)
ordH <- order(szH, decreasing = TRUE)
cat(sprintf("K %d, of one %d, two largest %d and %d\n",
            length(grpH), sum(szH == 1), szH[ordH[1]], szH[ordH[2]]))
for (k in 1:2) {
  Ak <- grpH[[ordH[k]]]
  cat(sprintf("  group %d: %d sites, lat %.1f-%.1f, lon %.1f-%.1f, shape %+.3f\n",
              k, length(Ak), min(lat[Ak]), max(lat[Ak]), min(lon[Ak]), max(lon[Ak]),
              fitH$shape[Ak][1]))
}
inH <- gfH$group_size > 1
cat(sprintf("interval ratio over the %d grouped sites: median %.2f, 95%% point %.2f\n",
            sum(inH), median(lenH[inH]), quantile(lenH[inH], 0.95)))
cat("  the shortest intervals of any graph tried, and the least meaningful groups:\n")
cat("  sites that far apart are nearly independent, so pooling them really does\n")
cat("  add information -- about a shape they have no reason to share.\n")

## mesh = "grey70": with 996 Voronoi cells a black mesh competes with the two
## coloured regions, and leaving it out hides that one cell is one site.
outmark <- numeric(J)
outmark[grpH[[ordH[1]]]] <- 1
outmark[grpH[[ordH[2]]]] <- 2
pdf(file.path(out, "SupFigure13.pdf"), width = 5, height = 5)
HeatmapMark(outmark, lon, lat, "Group", TRUE, mesh = "grey70"); dev.off()

cat(sprintf("\nfiles written to %s\n", normalizePath(out, winslash = "/")))
invisible(list(tabS = tabS, fits = fits, cw = cw, gf = gf,
               fitH = fitH, gfH = gfH, emH = emH))
}

##demo
#SupplementSection2()
