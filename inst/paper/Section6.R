# ----------
## Paper: Structural grouping of extreme value models via graph fused lasso
## Topic: Application in Section 6
## Objective: Grouping of the shape parameter of daily rainfall at 996 Japanese
##            sites, and the 50-year return level of every group with a
##            confidence interval
## Results:
# 1. the numbers quoted in the text of Section 6 and of Supplement S2
# 2. app_final_<cutoff>.rds, which app_final_figures.R turns into Figures 4-6
#    and Table 1
##R version: R version 4.6.1
##R tools version: Rtools4.5
##----------
##
## This replaces the version that carried its own copy of the estimator. The
## estimator now comes from ../Simulation, which is the single implementation,
## and the three calls below are the whole method:
##
##   extremeGFL_data        the raw n x J matrix -> the exceedances
##   extremeGFL_fit         data and a graph -> a partition and estimates
##   extremeGFL_return_level  a fit -> the return level of every group and its
##                            confidence interval
##
## ApplicationSection6 has the following arguments.
# cutoff:     sites are joined by an edge when their tail dependence exceeds
#             this. FIXED IN ADVANCE at 0.76 and NOT selected by the criterion
#             -- see (1) below.
# lambda_num: points on the lambda grid. 100 is affordable because this is one
#             fit, not a Monte Carlo run.
# scad_a:     the a of the SCAD penalty, Fan and Li's 3.7.
# n0:         exceedances per site. The threshold selection is a prior analysis
#             and is not part of this program.
# level:      confidence level of the return-level interval.
# years:      the return period, in years, of the reported level.
#
## Two choices are made before any criterion is consulted.
##
## 1. The graph. It cannot be chosen by BIC, because comparing graphs leaves the
##    complexity of the candidate set out of the criterion: a denser graph offers
##    strictly more partitions, and nothing in -2l + d log n pays for that. Left
##    to the criterion the cutoff falls until every site is one group. So it is a
##    modelling decision. The sensitivity table of Supplement S2 reports six
##    values of it.
##
## 2. The range of lambda. By the same argument the range cannot be set by what
##    the criterion likes, and the method itself supplies a cap: the SCAD weight
##    of an edge is zero when d_e > a*lambda, so the screening does something
##    only while some edge is exempt, that is while
##        lambda < lambda* = max_e d_e / a.
##    Beyond the cap every weight is one, the penalty is a plain fused lasso, and
##    the criterion runs to the point where every connected component is a single
##    group. On this graph the cap is 0.394/3.7 = 0.1065.
##
## BIC then selects lambda inside that range, which is a nested comparison on a
## fixed candidate set and is what the criterion is for.
##----------

## The estimator comes from the package. APP is where the data files are
## expected: dataset.csv, location.csv and TailDep.csv, none of which ship with
## the package -- see the README for what they have to contain.
APP <- normalizePath(".", winslash = "/")
library(extremeGFL)
suppressPackageStartupMessages(library(igraph))  # the graph is built with it


ApplicationSection6 <- function(cutoff = 0.76, lambda_num = 100, scad_a = 3.7,
                                n0 = 116, level = 0.95, years = 50,
                                days_per_year = 153, save = TRUE)
{
## ------------------------------------------------------------------ data ----
Data <- read.csv(file.path(APP, "dataset.csv"), header = TRUE, fileEncoding = "shift_jis")
Location <- read.csv(file.path(APP, "location.csv"), header = TRUE, fileEncoding = "shift_jis")
TailDep <- read.csv(file.path(APP, "TailDep.csv"), header = TRUE)
J <- ncol(Data)

## The top n0 values of each site, the threshold being the (n0+1)-th largest and
## the excess taken over it less 1e-06 because the data are recorded to 0.5 mm.
## dat$Y keeps the time alignment -- the excess on a day the site exceeded, NA on
## a day it did not -- which is what the effective sample size and the sandwich
## variance need, since the dependence between sites shows itself in exceedances
## falling on the same day.
dat <- extremeGFL_data(Data, k = rep(n0, J))

## ----------------------------------------------------------------- graph ----
edge_mat <- as.matrix(TailDep[TailDep[[3]] > cutoff, 1:2])

## ----------------------------------------------- cluster-wise estimator ----
marginal <- gpd_cluster(dat$X)
gamma_ini <- marginal[, 1]
sigma_ini <- marginal[, 4]

## ------------------------------------------------------- lambda and fit ----
d <- abs(gamma_ini[edge_mat[, 1]] - gamma_ini[edge_mat[, 2]])
lambda_cap <- max(d) / scad_a

g <- make_empty_graph(n = J, directed = FALSE)
g <- add_edges(g, as.vector(t(edge_mat[, 1:2])))
cat(sprintf("graph: tail dependence > %.2f, %d edges, %d components\n",
            cutoff, nrow(edge_mat), components(g)$no))
cat(sprintf("pilot differences on the graph: median %.4f, q0.9 %.4f, max %.4f\n",
            median(d), quantile(d, 0.9), max(d)))
cat(sprintf("cap from the screening: lambda < max(d)/a = %.4f\n\n", lambda_cap))

fit <- extremeGFL_fit(dat, edge_mat, lambda_num = lambda_num,
                      gamma = gamma_ini, sigma = sigma_ini,
                      lambda_min = lambda_cap / 1000, lambda_max = lambda_cap,
                      scad_a = scad_a)
A <- fit$path
Group <- fit$Group

## ------------------------------------------------------- along the path ----
## What the screening is doing at each lambda, how coarse the partition is, and
## the total-sample BIC. bic.extremeGFL reports its criterion per cluster; the
## column below is the same quantity on the whole sample, which is what the text
## quotes.
FUK <- 121; HIR <- 209
tab <- data.frame(point = seq_along(A$lambda), lambda = A$lambda, K = A$cl_num,
                  df_eff = A$df_eff)
tab$w0 <- tab$w1 <- tab$largest <- NA_real_; tab$fuk_hir <- NA
for (i in seq_along(A$lambda)) {
  lam <- A$lambda[i]
  w <- ifelse(d <= lam, 1,
       ifelse(d <= scad_a * lam, (scad_a * lam - d) / ((scad_a - 1) * lam), 0))
  tab$w0[i] <- mean(w == 0); tab$w1[i] <- mean(w == 1)
  gi <- A$shape[, i]
  fused <- abs(gi[edge_mat[, 1]] - gi[edge_mat[, 2]]) < 1e-08
  g0 <- make_empty_graph(n = J, directed = FALSE)
  if (any(fused)) g0 <- add_edges(g0, as.vector(t(edge_mat[fused, 1:2, drop = FALSE])))
  cp <- components(g0)
  tab$largest[i] <- max(cp$csize)
  tab$fuk_hir[i] <- cp$membership[FUK] == cp$membership[HIR]
}
## gpd_logL returns the NEGATIVE log-likelihood, so 2*logL is already -2*loglik.
tab$BICtot <- 2 * sapply(seq_along(A$lambda),
                         function(i) gpd_logL(dat$X, A$shape[, i], A$scale[, i])) +
  A$df_eff * log(sum(dat$n0))
o <- which.min(tab$BICtot)

cat(sprintf("BIC minimum at point %d/%d: lambda %.5f, K %d, largest group %d\n",
            o, lambda_num, tab$lambda[o], tab$K[o], tab$largest[o]))
cat(sprintf("at that lambda: edges at weight 0 %.1f%%, at weight 1 %.1f%%\n",
            100 * tab$w0[o], 100 * tab$w1[o]))
cat(sprintf("Fukuoka and Hiroshima in the same group there: %s\n", tab$fuk_hir[o]))
cat(sprintf("monotone to the end: %s ; BIC at the cap %.0f, at the start %.0f\n\n",
            o == lambda_num, tab$BICtot[lambda_num], tab$BICtot[1]))

## ------------------------------------------------------- return levels ----
## tau is per observation, so a years-year level from days_per_year wet-season
## days is 1/(days_per_year*years). The cluster-wise version is the same call
## with no grouping, which is the interval of Theorem 1 as stated.
tau <- 1 / (days_per_year * years)
cw <- extremeGFL_return_level(NULL, tau = tau, level = level,
                              shape = gamma_ini, scale = sigma_ini,
                              threshold = dat$threshold, n0 = dat$n0,
                              n = dat$n, Y = dat$Y)
gf <- extremeGFL_return_level(fit, tau = tau, level = level)
len <- (gf$upper - gf$lower) / (cw$upper - cw$lower)

## ---------------------------------------------------- what the text says ----
sz <- lengths(Group)
cat(sprintf("groups %d: of one %d (%.0f%% of sites), 2-9 %d, 10-49 %d, 50+ %d; largest %d\n",
            length(sz), sum(sz == 1), 100 * sum(sz == 1) / J,
            sum(sz >= 2 & sz <= 9), sum(sz >= 10 & sz <= 49), sum(sz >= 50), max(sz)))
cat(sprintf("shape range %.3f to %.3f (cluster-wise %.3f to %.3f); mean |shift| %.4f\n",
            min(fit$shape), max(fit$shape), min(gamma_ini), max(gamma_ini),
            mean(abs(fit$shape - gamma_ini))))
cat(sprintf("sites whose shape moved by more than 0.05: %d; more than 0.1: %d\n",
            sum(abs(fit$shape - gamma_ini) > 0.05),
            sum(abs(fit$shape - gamma_ini) > 0.1)))
cat(sprintf("mean |change in the %d-year level| %.1f mm\n", years,
            mean(abs(gf$RL - cw$RL))))
cat(sprintf("interval: mean ratio %.3f, median %.3f, min %.3f; shorter %d, wider %d, unchanged %d\n",
            mean(len), median(len), min(len), sum(len < 0.999), sum(len > 1.001),
            sum(abs(len - 1) <= 0.001)))
infl <- (n0 * sz[sz > 1]) / vapply(Group[sz > 1], function(A) gf$n_eff[A[1]], 1)
cat(sprintf("dependence inflation n_A/n_A_eff over groups of size>1: median %.2f, max %.2f\n",
            median(infl), max(infl)))
ord <- order(sz, decreasing = TRUE)
A1 <- Group[[ord[1]]]
cat(sprintf("largest group: %d sites, lat %.1f-%.1f lon %.1f-%.1f, shape %+.3f, n_eff %.0f (nominal %d)\n",
            length(A1), min(Location$latitude[A1]), max(Location$latitude[A1]),
            min(Location$longitude[A1]), max(Location$longitude[A1]),
            fit$shape[A1][1], gf$n_eff[A1][1], n0 * length(A1)))

## ------------------------------------------------------------------ save ----
## The figure script reads fit$Best and fit$All, the shape the estimator had
## before extremeGFL_fit flattened them, so both names are kept here.
out <- list(tab = tab, fit = list(All = A, Best = fit), em = edge_mat, d = d,
            cap = lambda_cap, opt = o, cw = cw, gf = gf, dat = dat)
if (save) {
  f <- sprintf("app_final_%s.rds", sub("[.]", "_", format(cutoff)))
  saveRDS(out, file.path(APP, f))
  cat(sprintf("\nwritten to %s\n", f))
}
invisible(out)
}

##demo
#ApplicationSection6(cutoff = 0.76)
