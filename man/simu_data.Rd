\name{simu_data}
\alias{simu_data}
\alias{simu_data2}
\alias{uniform_cor}
\alias{mixed_gpd}
\title{Dependent generalized Pareto clusters, for the simulation study}
\description{
Generates \code{J} clusters of generalized Pareto observations with a common
dependence across clusters at each time point, which is what the simulation
study of the paper is run on. \code{simu_data2} generates the mixed model of
Section S1.3, where each cluster is generalized Pareto only above a threshold.
}
\usage{
simu_data(n, gamma, sigma, period = 200, rho = 0)

simu_data2(n, u, gamma, sigma, rho = 0, period = 200)

uniform_cor(n, d, rho = 0)

mixed_gpd(n, u, sigma, gamma, U)
}
\arguments{
  \item{n}{observations per cluster.}
  \item{gamma, sigma}{the true shape and scale of each cluster, of length
    \code{J}. For \code{mixed_gpd}, single numbers.}
  \item{period}{the return period at which the true return level is reported,
    in observations. The level returned is the one exceeded with probability
    \code{1/period} per observation.}
  \item{rho}{dependence between clusters. The clusters share a Gaussian copula
    with this equicorrelation at each time point; \code{rho = 0} makes them
    independent.}
  \item{u}{the threshold above which the mixed model of \code{simu_data2} is
    generalized Pareto.}
  \item{d}{number of columns for \code{uniform_cor}.}
  \item{U}{a vector of uniform variates for \code{mixed_gpd} to transform.}
}
\details{
The clusters are dependent but the estimator treats them as independent within
a group, which is what makes the pooled likelihood a composite one and the
sandwich variance necessary. \code{rho} is therefore the setting that matters
most in the simulation: at \code{rho = 0.9}, fifty clusters can be worth about
five.
}
\value{
\code{simu_data} and \code{simu_data2} return a list with \code{Data}, the
\code{n} by \code{J} matrix of observations in time order, and \code{rl}, the
true return level of each cluster at \code{period}.

\code{uniform_cor} returns an \code{n} by \code{d} matrix of correlated uniform
variates and \code{mixed_gpd} a vector of length \code{n}.
}
\references{
Yoshida, T., Momoki, K. and Kawano, S. (2026).
Structural grouping of extreme value models via graph fused lasso.
arXiv:2602.15291.
}
\seealso{\code{\link{extremeGFL_data}}, \code{\link{extremeGFL_fit}}}
\examples{
set.seed(1)
J <- 20; n <- 120
sim <- simu_data(n, rep(c(0.3, -0.1), each = 10), rep(30, J),
                 rho = 0.9, period = 2 * n)
dim(sim$Data)
round(sim$rl[1:5], 1)

## how far dependence goes: the whole thing pooled, nominally 2400 observations
d  <- extremeGFL_data(sim$Data, w = rep(0, J))
cw <- gpd_cluster(d$X)
gpd_sandwich_group(d$Y, 1:J, mean(cw[, 1]), cw[, 4])$n_eff
}
\keyword{datagen}
