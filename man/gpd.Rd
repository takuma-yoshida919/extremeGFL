\name{gpd_cluster}
\alias{gpd_cluster}
\alias{gpd_cluster_opt}
\alias{gpd_logL}
\alias{gpd_sandwich_group}
\alias{gpd_neff_group}
\alias{gpd_refit_groups}
\alias{scad_weight}
\alias{homogeneity_edge}
\title{The pieces: cluster-wise fits, the sandwich variance, the SCAD weights}
\description{
The parts of the method, useful on their own. \code{gpd_cluster} is the
cluster-wise (independent) maximum likelihood fit that serves as both the pilot
estimate and the benchmark; \code{gpd_sandwich_group} is where the dependence
between clusters enters; \code{scad_weight} is the penalty weight of each edge.
}
\usage{
gpd_cluster(X, K = NULL)

gpd_cluster_opt(X, k_min = 30L, k_max = 500L)

gpd_logL(X, g, s)

gpd_sandwich_group(Dat, A, gamma, sigma_A)

gpd_neff_group(Dat, A, gamma, sigma_A)

gpd_refit_groups(X, groups, gamma_start, sigma_start, max_sweep = 50L,
    tol = 1e-10, n_newton = 30L)

scad_weight(weight, edge, lambda, a = 3.7)

homogeneity_edge(gamma)
}
\arguments{
  \item{X}{a list of numeric vectors, the excesses of each cluster over its
    threshold, in decreasing order.}
  \item{K}{number of exceedances to use from each element of \code{X};
    \code{NULL} uses all of them.}
  \item{k_min, k_max}{the range of exceedance counts \code{gpd_cluster_opt}
    searches over.}
  \item{g, s}{vectors of shape and scale, one per cluster.}
  \item{Dat}{an \code{n} by \code{J} matrix of excesses in their original row
    positions, \code{NA} on a time point at which a cluster did not exceed its
    threshold. This is \code{Y} of \code{\link{extremeGFL_data}}; the time
    alignment is the point, since the dependence between clusters shows itself
    in exceedances that fall on the same day.}
  \item{A}{the cluster indices of one group.}
  \item{gamma}{the pooled shape of that group, a single number. For
    \code{homogeneity_edge}, a vector of shape estimates.}
  \item{sigma_A}{the scale of each cluster of the group.}
  \item{groups}{a list of index vectors, the partition to refit.}
  \item{gamma_start, sigma_start}{starting values for the refit.}
  \item{max_sweep, tol, n_newton}{controls of the refit: sweeps over the groups,
    the convergence tolerance, and Newton steps per scale.}
  \item{weight}{the vector whose differences the SCAD weights are evaluated at,
    usually the pilot shape.}
  \item{edge}{a two-column matrix of indices, one row per edge.}
  \item{lambda, a}{the tuning parameter and the \eqn{a} of the SCAD penalty.}
}
\details{
\code{gpd_sandwich_group} builds the sandwich \eqn{H^{-1} J H^{-1}} over
\eqn{(\gamma, \sigma_1, \ldots, \sigma_m)} of the group and returns the
effective sample size of the pooled shape,
\deqn{n_A^{\mathrm{eff}} = (\hat\gamma + 1)^2 / [H^{-1} J H^{-1}]_{11},}
together with the shape--scale covariance of each cluster. \eqn{J} is the outer
product of the per-time-point scores summed over the clusters of the group, so
it collects the covariance between clusters that exceed together; it carries no
cross-time terms, so serial dependence within a cluster is not in it.
\code{gpd_neff_group} returns the effective size alone.

\code{scad_weight} returns one when the pilot difference of an edge is at most
\code{lambda} and zero when it exceeds \code{a * lambda}, so a constant
\code{weight} gives weights identically one at every \code{lambda} -- which is
how \code{penalty = "lasso"} is implemented without a separate code path.

\code{homogeneity_edge} builds the edge list of the graph that joins clusters
whose pilot estimates are close, used in the supplement of the paper as a
counter-example: such a graph ignores space and follows the estimation error.
}
\value{
\code{gpd_cluster} returns a matrix with one row per cluster: the shape is
column 1 and the scale column 4, and the remaining columns hold the return
level and its interval under the cluster-wise fit.

\code{gpd_cluster_opt} returns a list with \code{k}, the chosen exceedance
count, \code{sensitivity}, a two-column matrix of \code{k} and the loss, and
\code{summary}, the fit at \code{k}.

\code{gpd_logL} returns the \strong{negative} log-likelihood summed over
clusters.

\code{gpd_sandwich_group} returns a list with \code{n_eff}, \code{cov_gs} and
\code{ok}; \code{ok} is \code{FALSE} when the sandwich was not trustworthy, in
which case \code{n_eff} falls back on the exceedance count and \code{cov_gs} on
zero.

\code{gpd_neff_group} returns a single number, \code{gpd_refit_groups} a list of
the refitted shape and scale, \code{scad_weight} one weight per edge, and
\code{homogeneity_edge} a three-column matrix of the two indices and their
difference.
}
\references{
Fan, J. and Li, R. (2001). Variable selection via nonconcave penalized
likelihood and its oracle properties. \emph{Journal of the American Statistical
Association} \bold{96}, 1348--1360.

Yoshida, T., Momoki, K. and Kawano, S. (2026).
Structural grouping of extreme value models via graph fused lasso.
arXiv:2602.15291.
}
\seealso{\code{\link{extremeGFL_fit}}, \code{\link{extremeGFL_return_level}}}
\examples{
set.seed(1)
J <- 20; n <- 200
sim <- simu_data(n, rep(0.2, J), rep(30, J), rho = 0.8, period = 2 * n)
d <- extremeGFL_data(sim$Data, w = rep(0, J))

cw <- gpd_cluster(d$X)
head(cw[, c(1, 4)])                       # shape and scale

## what pooling the whole thing would be worth: the exceedance count against
## the effective sample size
sw <- gpd_sandwich_group(d$Y, 1:J, mean(cw[, 1]), cw[, 4])
c(exceedances = sum(d$n0), n_eff = sw$n_eff)

## the SCAD weight along lambda, on a chain graph
edge <- cbind(1:(J - 1), 2:J)
sapply(c(0.01, 0.05, 0.2), function(l) mean(scad_weight(cw[, 1], edge, l)))
}
\keyword{models}
