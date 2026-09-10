\name{extremeGFL_data}
\alias{extremeGFL_data}
\title{Exceedances of every cluster, in the two forms the estimator needs}
\description{
Turns a raw matrix of observations into the two views of the exceedances that
the estimator works with. The threshold is a modelling decision and this
function does not make one: give either a threshold per cluster or an exceedance
count per cluster.
}
\usage{
extremeGFL_data(Dat, w = NULL, k = NULL, tie_adjust = 1e-06)
}
\arguments{
  \item{Dat}{an \code{n} by \code{J} matrix or data frame. Rows are time points,
    columns are clusters, \code{NA} where a cluster has no observation at that
    time point.}
  \item{w}{a vector of thresholds, one per column of \code{Dat} (a single number
    is recycled). Exactly one of \code{w} and \code{k} must be given.}
  \item{k}{a vector of exceedance counts, one per column of \code{Dat} (a single
    number is recycled). The threshold of column \code{j} is then its
    \code{(k[j] + 1)}-th largest value.}
  \item{tie_adjust}{used only with \code{k}: the excesses are taken over the
    threshold less this, so that the \code{k}-th largest value is a strictly
    positive excess when the data are recorded to a coarse unit.}
}
\details{
The estimator needs the exceedances twice over. \code{X} is what the generalized
Pareto likelihood is evaluated on, and its elements have different lengths.
\code{Y} keeps the time alignment, and the effective sample size and the
sandwich variance are computed from it, because the dependence between clusters
shows itself in exceedances that fall at the same time point.
}
\value{
An object of class \code{"extremeGFL_data"}: a list with components
\item{X}{a list of \code{J} numeric vectors, the excesses over the threshold in
  decreasing order.}
\item{Y}{an \code{n} by \code{J} matrix holding the same excesses in their
  original row positions and \code{NA} everywhere else.}
\item{threshold}{the threshold of each cluster.}
\item{n0}{the number of exceedances of each cluster.}
\item{n, J}{the dimensions of \code{Dat}.}
\item{by}{\code{"threshold"} or \code{"count"}, according to which of \code{w}
  and \code{k} was given.}
}
\references{
Yoshida, T., Momoki, K. and Kawano, S. (2026).
Structural grouping of extreme value models via graph fused lasso.
arXiv:2602.15291.
}
\seealso{\code{\link{extremeGFL_fit}}, \code{\link{extremeGFL_return_level}}}
\examples{
set.seed(1)
J <- 20
Dat <- matrix(rexp(200 * J), 200, J)

d <- extremeGFL_data(Dat, k = rep(50, J))
str(d$X[1:2])
d$threshold[1:5]

## a threshold instead of a count
d2 <- extremeGFL_data(Dat, w = apply(Dat, 2, quantile, probs = 0.9))
d2$n0

## neither is an error, with the two recommended forms in the message
try(extremeGFL_data(Dat))
}
\keyword{datagen}
