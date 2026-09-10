## Shared setup for the application: data, thresholds, graphs.
##
## Everything up to and including the threshold choice is left exactly as it was
## in Section6.R: the top n0 = 116 values of each site, the excess taken over the
## (n0+1)-th largest with the 1e-06 adjustment for ties, and the thresholds that
## a prior analysis produced. Only what the graph fused lasso does with them is
## new.
##
## The estimator itself now comes from ../Simulation, which is where the 2026
## revision lives (post-selection refit, effective-df BIC, sandwich variance with
## the shape-scale covariance, SCAD weights on a quantile grid). The Application
## folder used to carry its own older copy of extremeGFL.R and an R-level ADMM in
## extremeGFLcore.cpp; on 2026-09-10, once Section6.R and SectionS2.R had been
## rewritten against the current implementation, those two were retired to
## _scratch/refit/old_impl/ so that nothing in this folder can load them.
##
## Written 2026-09-09.

APP <- normalizePath(".", winslash = "/")

suppressPackageStartupMessages({
  library(Rcpp); library(RcppArmadillo); library(igraph)
  library(data.table); library(matrixStats)
})

library(extremeGFL)

## ---------------------------------------------------------------- data ----
Data <- read.csv(file.path(APP, "dataset.csv"), header = TRUE, fileEncoding = "shift_jis")
Location <- read.csv(file.path(APP, "location.csv"), header = TRUE, fileEncoding = "shift_jis")
J <- ncol(Data)
n <- nrow(Data)
n0 <- 116          # effective sample size per site, from the prior analysis

X <- vector("list", J)
threshold <- numeric(J)
## Dat keeps the time alignment: the excess on a day the site exceeded, NA on a
## day it did not. gpd_sandwich_group treats NA as a structural zero, so the
## covariance across sites is driven by exceedances that fall on the same day -
## which is what the tail dependence between sites means.
Dat <- matrix(NA_real_, n, J)
for (j in 1:J) {
  y <- Data[, j]
  ok <- which(!is.na(y))
  o <- ok[order(y[ok], decreasing = TRUE)]
  top <- o[1:n0]                       # the n0 largest days of this site
  thr <- y[o[n0 + 1]]
  threshold[j] <- thr
  X[[j]] <- y[top] - (thr - 1e-06)
  Dat[top, j] <- X[[j]]
}
names(X) <- colnames(Data)
ex_rate <- n0 / n

## ------------------------------------------------------- cluster-wise ----
marginal <- gpd_cluster(X)
gamma_ini <- marginal[, 1]
sigma_ini <- marginal[, 4]

## ------------------------------------------------------------ graphs ----
TailDep <- fread(file.path(APP, "TailDep.csv"))

## (a) tail dependence above a cutoff, as in Section 6
graph_taildep <- function(cutoff) {
  keep <- TailDep[[3]] > cutoff
  as.matrix(TailDep[keep, 1:2])
}

## (b) each site joined to its k nearest neighbours by great-circle distance.
## The coordinates are in location.csv and were not used by the analysis before.
graph_knn <- function(k) {
  lat <- Location$latitude * pi / 180
  lon <- Location$longitude * pi / 180
  ## haversine on a sphere of radius 6371 km, in blocks to keep memory bounded
  nb <- matrix(0L, J, k)
  for (j in 1:J) {
    dlat <- lat - lat[j]; dlon <- lon - lon[j]
    a <- sin(dlat / 2)^2 + cos(lat[j]) * cos(lat) * sin(dlon / 2)^2
    d <- 2 * 6371 * asin(pmin(1, sqrt(a)))
    d[j] <- Inf
    nb[j, ] <- order(d)[1:k]
  }
  e <- cbind(rep(1:J, each = k), as.vector(t(nb)))
  e <- t(apply(e, 1, sort))            # undirected: keep one copy of each pair
  unique(e)
}

## distance in km between the two ends of an edge, for describing a graph
edge_km <- function(em) {
  lat <- Location$latitude * pi / 180
  lon <- Location$longitude * pi / 180
  a <- sin((lat[em[, 2]] - lat[em[, 1]]) / 2)^2 +
    cos(lat[em[, 1]]) * cos(lat[em[, 2]]) * sin((lon[em[, 2]] - lon[em[, 1]]) / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

describe_graph <- function(em, lab) {
  g <- make_empty_graph(n = J, directed = FALSE)
  if (nrow(em) > 0) g <- add_edges(g, as.vector(t(em[, 1:2, drop = FALSE])))
  cp <- components(g)
  km <- edge_km(em)
  d <- abs(gamma_ini[em[, 1]] - gamma_ini[em[, 2]])
  data.frame(graph = lab, edges = nrow(em), components = cp$no,
             singletons = sum(cp$csize == 1), largest = max(cp$csize),
             km_median = median(km), km_max = max(km),
             d_median = median(d), d_q90 = as.numeric(quantile(d, 0.9)))
}

## ------------------------------------------------- return level ----
## The 50-year level and its 95% interval. groups = NULL gives the cluster-wise
## version. For a group of more than one site the shape variance uses the
## sandwich effective sample size and the interval carries the shape-scale
## covariance term.
##
## Some sites have a cluster-wise shape of exactly zero, where
## sigma/(gamma(gamma+1)) * (t^gamma - 1) divides by zero, so the level is
## computed by one function that takes the limit there and the delta-method
## derivatives are taken numerically from it. The derivative with respect to
## sigma is exact, (R - threshold)/sigma, the level being linear in sigma.
RL_YEAR <- 50
RL_M <- 153 * RL_YEAR
RL_p <- 1 / RL_M
RL_t <- ex_rate / RL_p

## The level and the interval now come from extremeGFL_return_level in
## ../Simulation/extremeGFL.R, which is the single implementation of both. This
## folder used to carry its own copy; the two agree to 1e-15 in relative terms
## except that the master multiplies the standard error by qnorm(1-(1-level)/2)
## where the copy had a hard-coded 1.96, which moves an endpoint of the 50-year
## level by at most 0.04 mm. return_level is kept as the name the app_*.R scripts
## call, with the same arguments and the same columns.
return_level <- function(gam, sig, groups = NULL) {
  r <- extremeGFL_return_level(NULL, tau = RL_p, shape = gam, scale = sig,
                        groups = groups, threshold = threshold,
                        n0 = n0, n = n, Y = Dat)
  data.frame(RL = r$RL, lower = r$lower, upper = r$upper,
             neff = r$n_eff, size = r$group_size)
}

## Rfun is kept because app_recompute.R and the figure scripts call it directly.
Rfun <- function(g, s, thr, t = RL_t) {
  out <- numeric(length(g))
  z <- abs(g) < 1e-08
  out[z] <- thr[z] + s[z] * log(t)
  gg <- g[!z]
  out[!z] <- thr[!z] + s[!z] / (gg * (gg + 1)) * (t^gg - 1)
  out
}
