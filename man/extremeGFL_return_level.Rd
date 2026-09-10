\name{extremeGFL_return_level}
\alias{extremeGFL_return_level}
\title{Return level of every cluster, with the interval this method produces}
\description{
The return level of every cluster and a confidence interval for it. The variance
of the pooled shape divides by the effective sample size of its group rather
than by the number of exceedances, and the interval carries the shape--scale
covariance, so this is not the ordinary generalized Pareto interval and does not
become it on its own.
}
\usage{
extremeGFL_return_level(fit, tau, level = 0.95, cross = TRUE,
                        shape = NULL, scale = NULL, groups = NULL,
                        threshold = NULL, n0 = NULL, n = NULL, Y = NULL)
}
\arguments{
  \item{fit}{an object from \code{\link{extremeGFL_fit}}, or \code{NULL} when
    the pieces are supplied individually.}
  \item{tau}{the exceedance probability, \strong{per observation}. A 50-year
    level from 153 wet-season days a year is \code{tau = 1/(153*50)}.}
  \item{level}{confidence level of the interval.}
  \item{cross}{include the shape--scale covariance term of the delta method.
    It does not vanish under dependence between clusters, even though the
    parameterisation is orthogonal.}
  \item{shape, scale, groups, threshold, n0, n, Y}{the pieces of the fit, for a
    caller who has them without an \code{extremeGFL_fit} object. \code{groups}
    is a list of index vectors, \code{Y} the time-aligned matrix of excesses
    (see \code{\link{extremeGFL_data}}). Anything not given is taken from
    \code{fit}. With \code{groups = NULL} every cluster stands alone, which is
    the cluster-wise interval.}
}
\details{
For a cluster in a group with pooled shape \eqn{\gamma}, scale \eqn{\sigma_j},
threshold \eqn{w_j} and exceedance probability \eqn{\xi_j = n_{0j}/n}, the level
is
\deqn{R_j = w_j + \frac{\sigma_j}{\gamma(\gamma+1)}
      \left\{ (\xi_j/\tau)^{\gamma} - 1 \right\},}
with the limit \eqn{w_j + \sigma_j \log(\xi_j/\tau)} at \eqn{\gamma = 0}. The
level is computed by one function that takes that limit, so a group whose shape
estimate is exactly zero is handled like any other, and the delta-method
derivatives in \eqn{\gamma} and \eqn{\xi} are taken from it numerically.

A group of one gets the model-based variance, \eqn{(\gamma+1)^2/n_0} and no
covariance term, which is the ordinary interval. That is a deliberate branch and
not the group formulae collapsing: for one cluster the sandwich sees only the
failure of Bartlett's second identity, and at the sample sizes extreme value
analysis works with an empirical variance of the score carries no usable
information about it.
}
\value{
A data frame with one row per cluster and columns \code{cluster}, \code{shape},
\code{scale}, \code{threshold}, \code{RL}, \code{lower}, \code{upper},
\code{n_eff} and \code{group_size}. Compare \code{n_eff} with
\code{group_size * n0} before reading the group size as the gain.
}
\references{
Kent, J. T. (1982). Robust properties of likelihood ratio tests.
\emph{Biometrika} \bold{69}, 19--27.

Yoshida, T., Momoki, K. and Kawano, S. (2026).
Structural grouping of extreme value models via graph fused lasso.
arXiv:2602.15291.
}
\seealso{\code{\link{extremeGFL_fit}}, \code{\link{gpd_sandwich_group}}}
\examples{
set.seed(1)
J <- 40; n <- 120
gamma <- rep(c(0.30, -0.15), each = 20)
sigma <- rep(c(40, 30), each = 20)
sim <- simu_data(n, gamma, sigma, rho = 0.5, period = 2 * n)
d <- extremeGFL_data(sim$Data, w = rep(0, J))
fit <- extremeGFL_fit(d, cbind(1:(J - 1), 2:J), lambda_num = 10)

rl <- extremeGFL_return_level(fit, tau = 1 / (2 * n), level = 0.95)
head(rl[, c("RL", "lower", "upper", "n_eff", "group_size")])

## the cluster-wise interval, for comparison
cw <- gpd_cluster(d$X)
rl0 <- extremeGFL_return_level(NULL, tau = 1 / (2 * n),
                               shape = cw[, 1], scale = cw[, 4],
                               threshold = d$threshold, n0 = d$n0,
                               n = d$n, Y = d$Y)
summary((rl$upper - rl$lower) / (rl0$upper - rl0$lower))
}
\keyword{models}
