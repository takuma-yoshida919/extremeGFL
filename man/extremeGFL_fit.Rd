\name{extremeGFL_fit}
\alias{extremeGFL_fit}
\title{Group the shape parameters over a graph}
\description{
Fits a generalized Pareto distribution to every cluster and pools the shape
parameters of clusters joined by an edge, by a fused lasso penalty with SCAD
weights. The selected partition is refitted without the penalty. With
\code{lambda = NULL} the tuning parameter is selected by an information
criterion built on an effective sample size.
}
\usage{
extremeGFL_fit(dat, edge_mat, w = NULL, k = NULL,
               lambda = NULL, lambda_num = 100,
               penalty = c("scad", "lasso"),
               gamma = NULL, sigma = NULL, ...)
}
\arguments{
  \item{dat}{an object from \code{\link{extremeGFL_data}}, or a raw \code{n} by
    \code{J} matrix together with \code{w} or \code{k}.}
  \item{edge_mat}{a two-column matrix of cluster indices, one row per edge of
    the graph. The graph is a modelling decision; see the note below.}
  \item{w, k}{passed to \code{\link{extremeGFL_data}} when \code{dat} is a raw
    matrix.}
  \item{lambda}{a single value of the tuning parameter, or \code{NULL} to select
    it over a grid.}
  \item{lambda_num}{number of points on that grid.}
  \item{penalty}{\code{"scad"} weights each edge by the SCAD derivative at its
    pilot difference, so that a pair which already looks far apart is exempted;
    \code{"lasso"} gives every edge the same weight, which is the original
    fused lasso.}
  \item{gamma, sigma}{a pilot estimate of the shape and scale of every cluster.
    \code{NULL} computes the cluster-wise maximum likelihood fit internally.
    Supply one to avoid fitting it twice when it is also needed elsewhere.}
  \item{...}{passed to \code{\link{bic.extremeGFL}} or \code{\link{extremeGFL}};
    \code{lambda_min}, \code{lambda_max} and \code{scad_a} are the usual ones.}
}
\details{
The graph cannot be chosen by the criterion. A denser graph offers strictly more
partitions, and the criterion charges nothing for the size of the candidate set,
so it prefers the denser graph as a matter of course; on a connected graph, down
to a single group containing everything. Fix the graph in advance and report a
sensitivity analysis over it.

The range of \code{lambda} is bounded by the penalty itself. The SCAD weight of
an edge is zero once its pilot difference exceeds \code{scad_a * lambda}, so the
screening separates edges only while some edge is exempt, that is while
\code{lambda < max(d) / scad_a} with \code{d} the pilot differences on the
graph. Past that point every weight is one and the criterion runs to total
pooling, so pass \code{lambda_max} equal to that cap.
}
\value{
An object of class \code{"extremeGFL_fit"}: the selected fit, with components
including
\item{shape, scale}{the shape of every cluster after the post-selection refit,
  equal within a group, and the scale of every cluster, never pooled.}
\item{Group}{the partition, as a list of index vectors.}
\item{cl_num}{the number of groups.}
\item{lambda, opt}{the selected value and its position on the grid.}
\item{BIC, AIC, logL, df_eff}{the criterion and its parts.}
\item{path}{the whole path over \code{lambda}, or \code{NULL} if a single
  \code{lambda} was given.}
\item{data}{the \code{extremeGFL_data} object used.}
\item{pilot}{the pilot shape and scale.}
}
\references{
Fan, J. and Li, R. (2001). Variable selection via nonconcave penalized
likelihood and its oracle properties. \emph{Journal of the American Statistical
Association} \bold{96}, 1348--1360.

Yoshida, T., Momoki, K. and Kawano, S. (2026).
Structural grouping of extreme value models via graph fused lasso.
arXiv:2602.15291.
}
\seealso{\code{\link{extremeGFL_data}}, \code{\link{extremeGFL_return_level}},
  \code{\link{extremeGFL}}}
\examples{
set.seed(1)
J <- 40; n <- 120
gamma <- rep(c(0.30, -0.15), each = 20)
sigma <- rep(c(40, 30), each = 20)
sim <- simu_data(n, gamma, sigma, rho = 0.5, period = 2 * n)

## fully generalized Pareto, so the threshold is zero
d <- extremeGFL_data(sim$Data, w = rep(0, J))

## a chain graph
edge_mat <- cbind(1:(J - 1), 2:J)

cw  <- gpd_cluster(d$X)[, 1]
cap <- max(abs(cw[edge_mat[, 1]] - cw[edge_mat[, 2]])) / 3.7
fit <- extremeGFL_fit(d, edge_mat, lambda_num = 10,
                      lambda_min = cap / 1000, lambda_max = cap)
length(fit$Group)
lengths(fit$Group)
}
\keyword{models}
