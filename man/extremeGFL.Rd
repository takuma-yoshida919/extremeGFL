\name{extremeGFL}
\alias{extremeGFL}
\alias{bic.extremeGFL}
\alias{extremeGFL_lambda_max}
\title{The estimator underneath: one value of lambda, or a path over it}
\description{
\code{extremeGFL} solves the penalised problem at a single \code{lambda} by
ADMM and refits the resulting partition. \code{bic.extremeGFL} runs a path over
\code{lambda} with a warm start and selects a point by an information criterion.
\code{extremeGFL_lambda_max} returns the largest pilot difference on the graph,
or a quantile of them.

Most callers want \code{\link{extremeGFL_fit}}, which wraps these and takes the
data in the form \code{\link{extremeGFL_data}} produces.
}
\usage{
extremeGFL(X, gamma = NULL, sigma = NULL, edge_mat = NULL, weight = NULL,
    lambda = 0.01, warm = NULL, penalty = c("scad", "lasso"),
    n_scale = NULL, scad_a = 3.7, refit = TRUE, stop_rule = 1,
    stop_minit = 100L, stop_W = 50L, stop_delta = 2L, stop_delta_rel = 0.01,
    stop_W_long = 500L, stop_minit_long = 300L, dual_rescale = FALSE,
    relax = 1, rho_min = 64, dual_seed = 0L, iter_max = 800L,
    Dat = NULL)

bic.extremeGFL(X, gamma = NULL, sigma = NULL, edge_mat = NULL, weight = NULL,
    lambda_num = 100, penalty = c("scad", "lasso"), lambda_min = NULL,
    lambda_max = NULL, weight_prob = 0.99, weight_prob_min = 0.01,
    log_grid = TRUE, ratio = 1000, n_scale = NULL, scad_a = 3.7,
    criterion = c("BIC", "AIC"), refit = TRUE, stop_rule = 1,
    stop_minit = 100L, stop_W = 50L, stop_delta = 2L, stop_delta_rel = 0.01,
    stop_W_long = 500L, stop_minit_long = 300L, dual_rescale = FALSE,
    relax = 1, rho_min = 64, dual_seed = 0L, iter_max = 800L,
    Dat = NULL)

extremeGFL_lambda_max(weight, edge_mat, prob = 1)
}
\arguments{
  \item{X}{a list of numeric vectors, the excesses of each cluster over its
    threshold. \code{\link{extremeGFL_data}} produces one.}
  \item{gamma, sigma}{a pilot estimate of the shape and scale of every cluster.
    \code{NULL} computes \code{gpd_cluster(X)} internally.}
  \item{edge_mat}{a two-column matrix of cluster indices, one row per edge.}
  \item{weight}{the vector the SCAD weights are evaluated at, \code{NULL}
    meaning \code{gamma}. A constant vector gives weights identically one,
    which is what \code{penalty = "lasso"} does.}
  \item{lambda}{the tuning parameter, on the scale of the pilot differences.}
  \item{warm}{a previous solution to start from, as returned in the \code{warm}
    component; used by the path.}
  \item{penalty}{\code{"scad"} or \code{"lasso"}.}
  \item{n_scale}{scale applied to the penalty relative to the likelihood;
    \code{NULL} uses the convention of the paper.}
  \item{scad_a}{the \eqn{a} of the SCAD penalty. Fan and Li's 3.7.}
  \item{refit}{re-estimate the shape of every selected group by maximum
    likelihood without the penalty. Leave this \code{TRUE}: the penalised
    solution is shrunk, and only the partition is meant to be read from it.}
  \item{stop_rule, stop_minit, stop_W, stop_delta, stop_delta_rel,
    stop_W_long, stop_minit_long}{the stopping rule. Besides Boyd's
    two-residual test the solver stops when the partition has settled and stayed
    settled, because the dual residual does not go to zero at a point where the
    thresholding is discontinuous. \code{stop_rule = 0} leaves only Boyd's test.}
  \item{dual_rescale, relax, rho_min, dual_seed, iter_max}{ADMM controls: dual
    rescaling on a change of \code{lambda}, over-relaxation, the floor on the
    penalty parameter, the seeding of the dual variable, and the iteration cap.}
  \item{Dat}{the time-aligned matrix of excesses (\code{Y} of
    \code{\link{extremeGFL_data}}). Needed for the effective sample size in the
    criterion; without it the criterion falls back on the exceedance counts,
    which treats the clusters as independent.}
  \item{lambda_num}{number of points on the path.}
  \item{lambda_min, lambda_max}{the ends of the grid. \code{NULL} takes
    quantiles of the pilot differences at \code{weight_prob_min} and
    \code{weight_prob}. See the note in \code{\link{extremeGFL_fit}} about the
    cap \code{max(d)/scad_a}.}
  \item{weight_prob, weight_prob_min}{those quantiles.}
  \item{log_grid, ratio}{the grid is geometric by default, and \code{ratio} sets
    \code{lambda_min} when only \code{lambda_max} is known.}
  \item{criterion}{\code{"BIC"} or \code{"AIC"}, both on the effective degrees
    of freedom.}
  \item{prob}{\code{extremeGFL_lambda_max} returns \code{max(d)} when this is
    at least 1, and \code{quantile(d, prob)} otherwise.}
}
\value{
\code{extremeGFL} returns a list holding \code{shape} and \code{scale} after the
refit, \code{shape_pen} and \code{scale_pen} before it, the partition
\code{Group}, the number of groups \code{cl_num}, the criterion and its parts,
and diagnostics of the solver (\code{stopped_by}, \code{iter}, \code{primal},
\code{dual}, and summaries of the weights).

\code{bic.extremeGFL} returns a list with \code{All}, the whole path, and
\code{Best}, the selected fit in the same form as \code{extremeGFL}.

\code{extremeGFL_lambda_max} returns a single number.
}
\references{
Boyd, S., Parikh, N., Chu, E., Peleato, B. and Eckstein, J. (2011). Distributed
optimization and statistical learning via the alternating direction method of
multipliers. \emph{Foundations and Trends in Machine Learning} \bold{3}, 1--122.

Zou, H. and Li, R. (2008). One-step sparse estimates in nonconcave penalized
likelihood models. \emph{The Annals of Statistics} \bold{36}, 1509--1533.

Yoshida, T., Momoki, K. and Kawano, S. (2026).
Structural grouping of extreme value models via graph fused lasso.
arXiv:2602.15291.
}
\seealso{\code{\link{extremeGFL_fit}}}
\examples{
set.seed(1)
J <- 30; n <- 120
gamma <- rep(c(0.30, -0.15), each = 15)
sim <- simu_data(n, gamma, rep(30, J), rho = 0.5, period = 2 * n)
d <- extremeGFL_data(sim$Data, w = rep(0, J))
edge_mat <- cbind(1:(J - 1), 2:J)

## one lambda, with the pilot computed inside
f1 <- extremeGFL(d$X, edge_mat = edge_mat, lambda = 0.05, Dat = d$Y)
lengths(f1$Group)

## the cap on the range of lambda, then a short path inside it
cw  <- gpd_cluster(d$X)[, 1]
cap <- extremeGFL_lambda_max(cw, edge_mat) / 3.7
f2  <- bic.extremeGFL(d$X, edge_mat = edge_mat, lambda_num = 10,
                      lambda_min = cap / 1000, lambda_max = cap, Dat = d$Y)
f2$Best$cl_num
}
\keyword{models}
\keyword{optimize}
