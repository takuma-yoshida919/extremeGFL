# extremeGFL

Structural grouping of extreme value models via graph fused lasso.

R package accompanying

> Yoshida, T., Momoki, K. and Kawano, S. (2026).
> Structural grouping of extreme value models via graph fused lasso.
> arXiv:2602.15291.

## What it does

You have many clusters — sites, regions, periods — and a generalized Pareto
distribution fitted to the exceedances of each. Fitting them one at a time gives
a shape parameter per cluster and a return level with an interval so wide as to
be of little use; pooling all of them assumes one common tail, which is usually
false. This package pools only the clusters that a **graph** declares to be
neighbours, and lets the data decide how far that pooling goes.

Concretely, with `X_j` the excesses of cluster `j` over its threshold, the shape
parameters `γ_1, …, γ_J` are estimated by minimising

```
    Σ_j  −log-likelihood_j(γ_j, σ_j)  +  λ Σ_{(j,k) ∈ E}  w_jk |γ_j − γ_k|
```

over a graph `E`, solved by ADMM. Three things separate this from a plain fused
lasso, and each matters in practice:

* **SCAD weights** (Fan and Li, 2001) built from a pilot estimate, so that a
  pair which already looks far apart is exempted from the penalty rather than
  dragged together. `penalty = "lasso"` gives the unweighted version for
  comparison.
* **A post-selection refit.** The penalised solution is used only to read off
  the partition; the shape of each group is then re-estimated by maximum
  likelihood without the penalty, so the estimate carries no shrinkage bias.
* **A variance that knows the clusters are dependent.** Clusters in one group
  are pooled as if independent, which is a composite likelihood, so the
  information matrix is not the variance of the score. Every interval this
  package reports uses the sandwich form `H⁻¹JH⁻¹`, and the criterion that
  selects `λ` uses the resulting **effective sample size** rather than the
  number of exceedances. On the paper's rainfall data the two differ by a median
  factor of 1.6 and by up to 7.

## Installation

```r
# install.packages("remotes")
remotes::install_github("takuma-yoshida919/extremeGFL")
```

A C++ toolchain is needed (Rtools on Windows, Xcode command line tools on
macOS), as for any package with compiled code.

## Usage

Three calls. `Dat` is your data as an `n × J` matrix: rows are time points,
columns are clusters, `NA` where a cluster has no observation at that time.

```r
library(extremeGFL)

## 1. the exceedances. Give a threshold vector w OR an exceedance count vector k
d <- extremeGFL_data(Dat, k = rep(100, ncol(Dat)))

## 2. the fit. edge_mat is the two-column edge list of your graph
fit <- extremeGFL_fit(d, edge_mat, lambda_num = 100)

fit$shape        # the pooled shape of each cluster
fit$Group        # the selected partition, as a list of index vectors
fit$scale        # the scale of each cluster (never pooled)

## 3. the return level. tau is per observation: a 50-year level from 153
##    wet-season days a year is tau = 1/(153*50)
rl <- extremeGFL_return_level(fit, tau = 1 / (153 * 50), level = 0.95)
rl[, c("RL", "lower", "upper", "n_eff", "group_size")]
```

### The threshold is yours to choose

`extremeGFL_data()` will not pick one. Threshold selection is a separate
problem with a literature of its own, and the grouping is orthogonal to it, so
the function requires either a threshold per cluster or an exceedance count per
cluster and stops if given neither:

```r
w <- apply(Dat, 2, quantile, probs = 0.9, na.rm = TRUE)   # or
k <- rep(100, ncol(Dat))
```

### The graph is yours to choose, and it is not chosen by the criterion

The graph is a modelling decision, made before any criterion is consulted.
**It cannot be selected by BIC.** A denser graph offers strictly more
partitions, and `−2ℓ + d log n` charges nothing for the size of the candidate
set, so the criterion prefers the denser graph as a matter of course — on a
connected graph, down to a single group containing everything. Report a
sensitivity analysis over the graph instead; the paper's Section S2 does.

What the criterion *can* do is select `λ` on a fixed graph, which is a nested
comparison, and `extremeGFL_fit()` does that by default.

### The range of λ is bounded a priori

The SCAD weight of an edge is zero once its pilot difference `d_e` exceeds
`aλ`, so the screening distinguishes edges only while some edge is still
exempt, that is while

```
    λ  <  λ* = max_e d_e / a .
```

Past `λ*` every weight is one, the penalty is the plain fused lasso, and the
criterion runs to the point where every connected component collapses into one
group. Cap the grid there:

```r
d   <- abs(fit$pilot$shape[edge_mat[, 1]] - fit$pilot$shape[edge_mat[, 2]])
cap <- max(d) / 3.7
fit <- extremeGFL_fit(d_obj, edge_mat, lambda_num = 100,
                      lambda_min = cap / 1000, lambda_max = cap)
```

The paper's application makes this mistake instructive: run without the cap and
the criterion reports 413 groups with one of 110 sites, all of it from the
saturated region; inside the cap it reports 477 groups with a largest of 61.

### A worked example, with no data of your own

```r
library(extremeGFL)
set.seed(1)

J <- 200; n <- 120
## four blocks of fifty clusters, with a different shape in each
gamma <- rep(c(0.30, 0.20, -0.15, 0.25), each = 50)
sigma <- rep(seq(40, 20, length = 5), times = J / 5)

sim <- simu_data(n, gamma, sigma, rho = 0.9, period = 2 * n)

## the clusters are fully GPD here, so the threshold is zero
d <- extremeGFL_data(sim$Data, w = rep(0, J))

## a chain graph: each cluster joined to its four successors
edge_mat <- do.call(rbind, lapply(1:(J - 4), function(j)
  rbind(c(j, j + 1), c(j, j + 2), c(j, j + 3), c(j, j + 4))))

cw  <- gpd_cluster(d$X)[, 1]                       # the cluster-wise benchmark
dd  <- abs(cw[edge_mat[, 1]] - cw[edge_mat[, 2]])
cap <- max(dd) / 3.7                               # the range of lambda, a priori

fit <- extremeGFL_fit(d, edge_mat, lambda_num = 50,
                      lambda_min = cap / 1000, lambda_max = cap)

gid <- integer(J); for (i in seq_along(fit$Group)) gid[fit$Group[[i]]] <- i
cat(sprintf("groups %d, boundaries at %s (true 50, 100, 150)\n",
            length(fit$Group), paste(which(diff(gid) != 0), collapse = ", ")))
cat(sprintf("MSE of the shape, relative to cluster-wise: %.3f\n",
            mean((fit$shape - gamma)^2) / mean((cw - gamma)^2)))

rl <- extremeGFL_return_level(fit, tau = 1 / (2 * n))
head(rl[, c("RL", "lower", "upper", "n_eff", "group_size")])
```

On this seed it finds four groups with boundaries at 58, 100 and 150 against a
truth of 50, 100 and 150, and cuts the mean squared error of the shape to
**0.387** of the cluster-wise one.

Look at `n_eff` next to `group_size` in the output before reading too much into
any single group: the group of 58 has an effective sample of 588, about five
clusters' worth, because `rho = 0.9` makes these clusters strongly dependent.
Its pooled shape comes out at 0.408 where the truth is about 0.29 — some 2.3
standard errors out, which is what an effective sample that size buys. That is
the quantity the interval and the criterion are built on, and reading the group
size as the gain would overstate it by a factor of twelve here.

## Reproducing the paper

`inst/paper/` holds the scripts that produced every figure and table of the
paper. After installing the package:

```r
system.file("paper", package = "extremeGFL")   # where they are
```

| script | what it produces |
|---|---|
| `Section5.R` | Figures 1 and 2 — the simulation study |
| `SectionS11.R`, `SectionS12.R`, `SectionS13.R` | Supplement S1.1–S1.3 |
| `SectionS13_threshold.R` | the sensitivity to the threshold in Supplement S1.3 |
| `Section6.R` | the fit behind Section 6 and Table 1 |
| `SectionS2.R` | Supplement S2: SupFigure 8–14 and the cut-off table |
| `app_final_figures.R`, `JapanMaps.R` | the maps of Section 6 |

**The rainfall data is not included.** The application uses daily precipitation
at 996 Japanese sites, the sites' coordinates, a matrix of pairwise tail
dependence, and a shapefile of Japan for the maps. Redistribution rights for
these have not been established, so the repository ships code only. The scripts
of Section 6 and S2 expect, in their working directory:

| file | contents |
|---|---|
| `dataset.csv` | `n × J` daily precipitation, one column per site, `NA` where missing |
| `location.csv` | one row per site with `latitude` and `longitude` |
| `TailDep.csv` | one row per pair: site `i`, site `j`, tail dependence coefficient |
| `JPN_adm0.shp` | a polygon of Japan, for the maps only |

The tail dependence coefficients were computed with `extRemes::taildep`. The
simulation scripts need none of this and run as they are.

## Notes on the implementation

* The ADMM stops on Boyd's two-residual test, or when the partition has settled
  and stayed settled — the dual residual does not go to zero at a point where
  the thresholding is discontinuous, which is a property of the problem and not
  a failure of the solver.
* `gpd_cluster()` is the cluster-wise (independent) maximum likelihood fit, and
  is what `extremeGFL_fit()` uses as its pilot when `gamma` is not supplied.
* The scale parameter is never pooled. The parameterisation puts the shape
  orthogonal to it, and each scale is estimated from its own cluster; the
  interval for a return level nonetheless carries the shape–scale covariance,
  which does **not** vanish under dependence between clusters.
* A group of one keeps the model-based variance rather than its own sandwich.
  At the sample sizes extreme value analysis works with, an empirical `J` for a
  single cluster carries no usable information about `H − J` and overstates the
  effective size — measured on exactly specified GPD data at n = 116, it spans
  71 to 198 with a median of 133.

## License

GPL (>= 3). See `LICENSE.md`.
