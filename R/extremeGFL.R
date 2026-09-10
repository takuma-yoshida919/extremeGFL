
## extreme value modeling via graph fused lasso (GFL)
## "extremeGFL"     compute the GFL estimator with a specified tuning parameter
## "bic.extremeGFL" compute the GFL with tuning parameter selection
##                  ("criterion" chooses between BIC (default) and AIC)



## Largest lambda that is still worth looking at.
##
## lambda now lives on the same scale as |gamma~_j - gamma~_k| (the penalty is
## multiplied by n inside ADMM_GPD_GFL), so the SCAD weight rho_{lambda,a} equals
## 1 on every edge as soon as lambda >= max_e |gamma~_j - gamma~_k|. Past that
## point the screening of Section 3.2 has switched itself off and the estimator is
## the plain fused lasso, so the path is stopped there: whatever grouping the
## criterion picks is one the pilot estimates still endorse, which is the
## conservative reading of the method.
##
## The default uses the maximum. That is a single order statistic over thousands
## of noisy differences, so it moves around between replications; "prob" lets you
## use a quantile instead, which is steadier and, being O(n^{-1/2}) rather than
## O(1), tightens the cap as the sample grows.
extremeGFL_lambda_max <- function(weight, edge_mat, prob = 1) {
  if (is.null(edge_mat) || nrow(edge_mat) == 0) return(NA_real_)
  d <- abs(weight[edge_mat[, 1]] - weight[edge_mat[, 2]])
  as.numeric(if (prob >= 1) max(d) else quantile(d, prob, names = FALSE))
}

## "warm" carries the ADMM split variable u, dual variable s and step size rho
## from the previous point of a lambda path. The fixed point of the ADMM does not
## depend on the starting point, so this only reduces the iteration count.
## "n_scale" multiplies the penalty; NULL means the mean exceedance count.
## "scad_a" is SCAD's second parameter. 3.7 is Fan & Li's (2001) recommendation
## for the normal-mean problem in ordinary regression, not something derived for
## fusing GPD shape parameters. It sets how far apart the pilot differences must
## be before the screening can separate them: the useful range of lambda is
## d_within <= lambda < d_bdry/scad_a, non-empty only if the ratio exceeds
## scad_a. Keep it above 2 for continuity. See _scratch/DESIGN_2026-09-08.md.
## Stopping: Boyd's two-residual test is kept unchanged, and a second exit is
## added for the case it never reaches -- the grouping has settled. See
## ADMM_GPD_GFL in GraphFusedLasso.cpp. stop_rule=0 restores Boyd only.
extremeGFL <- function(X,gamma=NULL,sigma=NULL,edge_mat=NULL,weight=NULL,lambda=0.01,warm=NULL,
                       penalty=c("scad","lasso"),
                       n_scale=NULL,scad_a=3.7,refit=TRUE,
                       stop_rule=1,stop_minit=100L,stop_W=50L,
                       stop_delta=2L,stop_delta_rel=0.01,
                       stop_W_long=500L,stop_minit_long=300L,dual_rescale=FALSE,
                       relax=1.0,rho_min=64,dual_seed=0L,iter_max=800L,
                       Dat=NULL){

if (is.null(edge_mat)) {
  warning("No edge is specified. Proceeding without clustering structure.")
  edge_mat <- matrix(0, nrow = 0, ncol = 2)
}

## The pilot estimate is the cluster-wise maximum likelihood fit. It stays an
## argument so that a path over lambda can reuse one, but a caller who only wants
## a fit should not have to produce it, so gamma = NULL computes it here. The
## weights are evaluated at the pilot shape unless something else is asked for,
## which is the one-step local linear approximation of Zou and Li (2008).
if (is.null(gamma) || is.null(sigma)) {
  marg_pilot <- gpd_cluster(X)
  if (is.null(gamma)) gamma <- marg_pilot[, 1]
  if (is.null(sigma)) sigma <- marg_pilot[, 4]
}
if (is.null(weight)) weight <- gamma

## penalty = "scad": the weight of an edge is the SCAD derivative evaluated at
## the pilot difference |weight_j - weight_k|, so a pair that already looks far
## apart is exempted from the penalty (Section 3.2 of the paper).
##
## penalty = "lasso": every edge carries the same penalty, which is the original
## fused lasso of Tibshirani et al. (2005). It needs no separate code path:
## scad_weight returns one whenever the pilot difference is at most lambda, so a
## constant weight vector gives weights identically one for every edge and every
## lambda. The value of the constant is irrelevant and scad_a has no effect.
penalty <- match.arg(penalty)
if (penalty == "lasso") weight <- rep(0.0, length(X))

J <- length(X)
gamma_ini <- gamma
sigma_ini <- sigma

## The SCAD weight must be built from the cluster-wise (pilot) estimator supplied
## via "weight", not from the current iterate: see the one-step LLA formulation
## in Section 3.2 of the paper.
ns <- if(is.null(n_scale)) -1 else n_scale
if(is.null(warm)){
 fit <- ADMM_GPD_GFL(X,gamma_ini,sigma_ini,edge_mat,weight,lambda,n_scale=ns,scad_a=scad_a,
                     relax=relax,rho_min=rho_min,dual_seed=dual_seed,
                     iter_max=iter_max,
                     stop_rule=stop_rule,stop_minit=stop_minit,stop_W=stop_W,
                    stop_delta=stop_delta,stop_delta_rel=stop_delta_rel,
                     stop_W_long=stop_W_long,stop_minit_long=stop_minit_long)
}else{
 ## the dual must be rescaled when lambda changes; see ADMM_GPD_GFL
 lp <- if (isTRUE(dual_rescale) && !is.null(warm$lambda)) warm$lambda else -1
 fit <- ADMM_GPD_GFL(X,gamma_ini,sigma_ini,edge_mat,weight,lambda,
                     rho0=warm$rho, U_init=warm$U, S_init=warm$S, n_scale=ns, scad_a=scad_a,
                     lambda_prev=lp, relax=relax,rho_min=rho_min,dual_seed=dual_seed,
                     iter_max=iter_max,
                     stop_rule=stop_rule,stop_minit=stop_minit,stop_W=stop_W,
                    stop_delta=stop_delta,stop_delta_rel=stop_delta_rel,
                     stop_W_long=stop_W_long,stop_minit_long=stop_minit_long)
}

gamma_est <- fit$gamma
U_est <- fit$sparse
sigma_est <- fit$scale   ## sigma is updated inside the ADMM (second block of (3.14))

edges_zero <- matrix(edge_mat[U_est == 0, 1:2],ncol=2)
g <- make_empty_graph(n = J, directed = FALSE)
if (!is.null(edges_zero) && nrow(edges_zero) > 0) {
   g <- add_edges(g, as.vector(t(edges_zero)))
 }

group_new <- igraph::groups(components(g))

## Post-fusion refit.
##
## The ADMM returns a PENALISED estimate. The code used to turn it into a
## group-wise common shape with max(gamma_est[A]), which is the identity only if
## the primal residual has actually reached tolerance. It has not, so that
## maximum is an upward-biased order statistic whose bias grows with the group
## size and with the residual; see gpd_refit_groups in GraphFusedLasso.cpp.
##
## Given the partition, (gamma_A, sigma_A) is instead re-estimated by maximum
## likelihood in the low-dimensional model the partition defines. That is the
## same model gpd_neff_group builds the sandwich variance for, so the point
## estimate and the variance reported next to it finally refer to one estimator.
## A singleton reduces to the cluster-wise MLE: the penalty selects the grouping
## and no longer shrinks the estimate.
##
## The max() values are still computed and returned as shape_pen / scale_pen,
## because bic.extremeGFL warm starts the next lambda from them. The refit is
## therefore a pure post-processing step: the ADMM trajectory, the lambda path
## and the partition at every lambda are unchanged by it. What it does change is
## logL, and hence BIC and AIC, which is intended -- the criteria should compare
## models that are each fitted properly, not models fitted by an order statistic.
##
## refit=FALSE restores the previous behaviour exactly, so the two estimators can
## be compared on the same runs.
gamma_pen <- gamma_est
if(max(lengths(group_new))>1)
{
group_newU <- group_new[lengths(group_new)>1]
for(r in 1:length(group_newU))
{
A <- group_newU[[r]]
gamma_pen[A] <- max(gamma_pen[A])
}
}
## The scale parameters are refit at the final shape and for EVERY cluster.
## Singletons need it too: their gamma has also moved away from the pilot value,
## so leaving them on the pilot sigma would put them on a different footing from
## the grouped clusters and bias the BIC comparison.
sigma_pen <- gpd_sigma_mle(X, gamma_pen, sigma_est)

if(refit){
 rf <- gpd_refit_groups(X, group_new, gamma_est, sigma_est)
 gamma_est <- rf$shape
 sigma_est <- rf$scale
 refit_ok <- all(rf$converged)
 refit_sweep_max <- max(rf$sweeps)
}else{
 gamma_est <- gamma_pen
 sigma_est <- sigma_pen
 refit_ok <- NA
 refit_sweep_max <- NA_integer_
}

##Result
## gpd_logL returns the NEGATIVE log-likelihood, so 2*logL is already -2*loglik.
## The number of free parameters is K(lambda) shape groups plus J scale parameters.
logL <- gpd_logL(X,gamma_est,sigma_est)

## Effective degrees of freedom of the shape parameters.
##
## Under cross-cluster dependence the independence log-likelihood is
## over-confident: a group of m clusters carries far less information than its
## n_A observations suggest. Varin and Vidoni's composite-likelihood criterion
## replaces the parameter count by tr(J H^-1), which for a single pooled shape
## reduces to n_A / n_A_eff -- the reciprocal of what gpd_neff_group already
## returns. A singleton pools nothing and contributes 1.
##
## Measured on the Section 5 design at rho = 0.9 (2026-08-25): n_eff/n falls to
## 0.136 where fusion is heaviest, so df_eff is about 5x K there. Selection moves
## from a knife edge -- the nominal BIC separated two grid points by 0.0007, and a
## small change in the solver flipped it, moving the MSE ratio between 0.46 and
## 0.19 -- to a clear minimum at the MSE-optimal model. Where nothing fuses,
## n_eff/n = 1 and df_eff = K, so the correction is inert exactly where it should be.
##
## It needs the raw, time-ALIGNED data matrix (rows are the same time point in
## every cluster), which the sorted X has thrown away; without Dat the nominal
## count is used, so existing callers are unaffected.
df_nom <- length(group_new) + J
if (!is.null(Dat)) {
 n0_ <- lengths(X)
 df_sh <- 0
 for (Ag in group_new) {
  if (length(Ag) == 1) { df_sh <- df_sh + 1; next }
  ne <- gpd_neff_group(Dat, Ag, gamma_est[Ag][1], sigma_est[Ag])
  df_sh <- df_sh + sum(n0_[Ag])/max(ne, 1e-8)
 }
 df <- df_sh + J
} else df <- df_nom
n_eff <- sum(lengths(X))
BIC <- 2*logL + df*log(n_eff)
AIC <- 2*logL + df*2
## kept for comparison with the pre-2026-08-25 results
BIC_nom <- 2*logL + df_nom*log(n_eff)

Res <- list(
penalty = penalty,
shape=gamma_est,
scale=sigma_est,
## the raw ADMM shape, BEFORE any group-wise common value is imposed. Its
## within-group spread is exactly the primal residual the stopping rule controls,
## so it is what any claim about max() vs the refit has to be measured on.
shape_raw=fit$gamma,
## the penalised (max-convention) values, kept so that a lambda path warm
## starts from exactly what it used to and the refit cannot perturb it
shape_pen=gamma_pen,
scale_pen=sigma_pen,
refit = refit,
refit_converged = refit_ok,
refit_sweeps = refit_sweep_max,
sparse=U_est,
cl_num = length(group_new),
Group = group_new,
logL = logL/J,
AIC = AIC/J,
BIC = BIC/J,
BIC_nom = BIC_nom/J,
df_eff = df,
df_nom = df_nom,
converged = fit$converged,
## the grouping settled; this is the exit that actually fires on this problem
k_stable = fit$k_stable,
stopped_by = fit$stopped_by,   ## 0 iter_max, 1 Boyd, 2 grouping
## primal residual split into the part carried by edges the threshold fused and
## the rest; the first is the thresholding / gamma-step discontinuity
primal_fused = fit$primal_fused,
primal_free = fit$primal_free,
iter = fit$iter_used,
## residuals and the Boyd tolerances they were tested against, so the stopping
## rule can be judged on measurements rather than on the flag alone
primal = fit$primal,
dual = fit$dual,
eps_primal = fit$eps_primal,
eps_dual = fit$eps_dual,
## how much screening the SCAD weight is still doing at this lambda
weight_min = fit$weight_min,
weight_n_zero = fit$weight_n_zero,
weight_all_one = fit$weight_all_one,
## state of the ADMM, so the next point of a lambda path can warm start from it
warm = list(U=fit$sparse, S=fit$dual_var, rho=fit$rho_final, lambda=lambda)
)

return(Res)

}





## criterion: "BIC" (default, as in Section 3.3 of the paper) or "AIC".
## Both criteria are always computed and returned in $All, so a fitted path can
## be re-selected afterwards without refitting.
##
## BOTH ends of the lambda path are quantiles of the pilot differences
## |gamma~_j - gamma~_k| over the edges, so the grid sits on the scale of the
## signal it has to resolve and keeps the same shape as n changes. Leave
## lambda_min / lambda_max NULL to get that range automatically.
##
## weight_prob (upper end, default 0.99). At prob = 1 the path runs to
## max_e |gamma~_j - gamma~_k|, the point where every SCAD weight reaches 1 and
## the screening of Section 3.2 stops separating edges. That made lambda_max
## depend on a single extreme edge, and measured on the Section 5 design it put
## the top of the grid inside the region where the ADMM cannot converge: the
## selected lambda was one that hit the iteration cap in 45% of replicates.
## The 0.99 quantile trims only that top point. Note the chain graph has 4384
## edges of which just 100 (2.3%) cross a block boundary, so the edges that
## carry real signal sit above the 0.977 quantile and prob = 0.99 keeps them.
## A tighter choice such as 0.90 would cut them, and with them the two lambda
## where the MSE is best (measured: MSE ratio 0.19 becomes 0.46).
##
## weight_prob_min (lower end, default 0.01). Previously lambda_min was
## lambda_max/ratio, which tied it to the upper end for no statistical reason and
## left six of the ten grid points in a region where fusion changes nothing
## (MSE ratio above 0.976). The 0.01 quantile is deliberately loose rather than
## something like 0.05: it keeps a lambda at which almost nothing fuses, so the
## criterion can still decide that NOT fusing is best. That matters when the
## graph is misspecified -- Section S1.2 uses a homogeneity graph for exactly
## that reason -- and when n is large enough that the cluster-wise estimator is
## already good. ratio is kept only as a fallback if the quantile degenerates.
bic.extremeGFL <- function(X,gamma=NULL,sigma=NULL,edge_mat=NULL,weight=NULL,lambda_num=100,
                           penalty=c("scad","lasso"),
                           lambda_min=NULL,lambda_max=NULL,
                           weight_prob=0.99, weight_prob_min=0.01,
                           log_grid=TRUE, ratio=1000, n_scale=NULL, scad_a=3.7,
                           criterion=c("BIC","AIC"), refit=TRUE,
                           stop_rule=1,stop_minit=100L,stop_W=50L,
                           stop_delta=2L,stop_delta_rel=0.01,
                           stop_W_long=500L,stop_minit_long=300L,dual_rescale=FALSE,
                           relax=1.0,rho_min=64,dual_seed=0L,iter_max=800L,
                           Dat=NULL)
{

penalty <- match.arg(penalty)

##warning
if (!is.list(X)) stop("X must be a list of numeric vectors.")

## The pilot estimate is the cluster-wise maximum likelihood fit. It stays an
## argument so that a path over lambda can reuse one, but a caller who only wants
## a fit should not have to produce it, so gamma = NULL computes it here. The
## weights are evaluated at the pilot shape unless something else is asked for,
## which is the one-step local linear approximation of Zou and Li (2008).
if (is.null(gamma) || is.null(sigma)) {
  marg_pilot <- gpd_cluster(X)
  if (is.null(gamma)) gamma <- marg_pilot[, 1]
  if (is.null(sigma)) sigma <- marg_pilot[, 4]
}
if (is.null(weight)) weight <- gamma

if (is.null(edge_mat)) {
  warning("No edge is specified. Proceeding without clustering structure.")
  edge_mat <- matrix(0, nrow = 0, ncol = 2)
}
criterion <- match.arg(criterion)

## default lambda range: up to the point where the SCAD weights are all 1
if (is.null(lambda_max)) {
  ## The ends of the grid are quantiles of the pilot differences. With
  ## penalty = "lasso" the weights are flat but the differences are still the
  ## right scale for lambda, so the grid is built from the pilot estimates
  ## rather than from the (constant) weights the ADMM will receive.
  lambda_max <- extremeGFL_lambda_max(weight, edge_mat, weight_prob)
  if (!is.finite(lambda_max) || lambda_max <= 0)
    stop("could not derive lambda_max from the pilot estimates; pass it explicitly")
}
if (is.null(lambda_min)) {
  lambda_min <- extremeGFL_lambda_max(weight, edge_mat, weight_prob_min)
  if (!is.finite(lambda_min) || lambda_min <= 0) lambda_min <- lambda_max/ratio
}
if (lambda_min >= lambda_max)
  stop("lambda_min is not below lambda_max; check weight_prob_min / weight_prob")

 Lambda <- if (log_grid) 10^seq(log10(lambda_min), log10(lambda_max), length = lambda_num)
           else          seq(lambda_min, lambda_max, length = lambda_num)
 J <- length(X)
 Res_gamma <- matrix(0,J,lambda_num)
 Res_sigma <- matrix(0,J,lambda_num)
 ## penalised values, used only to warm start the next lambda
 Res_gamma_pen <- matrix(0,J,lambda_num)
 Res_sigma_pen <- matrix(0,J,lambda_num)
 Res_refit_conv <- logical(lambda_num)
 Res_kstab <- logical(lambda_num)
 Res_BICnom <- numeric(lambda_num)
 Res_dfeff <- numeric(lambda_num)
 Res_stopby <- integer(lambda_num)
 Res_cl <- numeric(lambda_num)
 Res_logL <- numeric(lambda_num)
 Res_AIC <- numeric(lambda_num)
 Res_BIC <- numeric(lambda_num)
 Res_conv <- logical(lambda_num)
 Res_wmin <- numeric(lambda_num)
 Res_sparse <- matrix(0,nrow(edge_mat),lambda_num)

 for(i in 1:lambda_num)
 {

  lambda <- Lambda[i]
  ## Warm start along the path: the shape and scale estimates AND the ADMM split
  ## variable u, dual variable s and step size rho are carried over from the
  ## previous lambda. Carrying the dual is what keeps the iteration count flat;
  ## re-deriving it from zero at every lambda is what made it grow.
  if(i==1){
  Res <- extremeGFL(X,gamma,sigma,edge_mat,weight,lambda,penalty=penalty,n_scale=n_scale,scad_a=scad_a,refit=refit,
                    stop_rule=stop_rule,stop_minit=stop_minit,stop_W=stop_W,
                    stop_delta=stop_delta,stop_delta_rel=stop_delta_rel,
                    stop_W_long=stop_W_long,stop_minit_long=stop_minit_long,
                    dual_rescale=dual_rescale,relax=relax,rho_min=rho_min,
                    dual_seed=dual_seed,iter_max=iter_max,Dat=Dat)
 }else{
 ## the PENALISED estimate continues the path, not the refit: the ADMM has a
 ## non-convex objective, so changing its starting point can change the fixed
 ## point it lands on, and the path must stay the one that was validated
 gamma_new <- Res_gamma_pen[,i-1]
 sigma_new <- Res_sigma_pen[,i-1]
 Res <- extremeGFL(X,gamma_new,sigma_new,edge_mat,weight,lambda,warm=warm_prev,penalty=penalty,
                    n_scale=n_scale,scad_a=scad_a,refit=refit,stop_rule=stop_rule,stop_minit=stop_minit,stop_W=stop_W,
                    stop_delta=stop_delta,stop_delta_rel=stop_delta_rel,
                    stop_W_long=stop_W_long,stop_minit_long=stop_minit_long,
                    dual_rescale=dual_rescale,relax=relax,rho_min=rho_min,
                    dual_seed=dual_seed,iter_max=iter_max,Dat=Dat)
 }
 warm_prev <- Res$warm
 Res_conv[i] <- isTRUE(Res$converged)
 Res_kstab[i] <- isTRUE(Res$k_stable)
 Res_stopby[i] <- Res$stopped_by
 Res_wmin[i] <- Res$weight_min
  Res_gamma[,i] <- Res$shape
  Res_sigma[,i] <- Res$scale
  Res_gamma_pen[,i] <- Res$shape_pen
  Res_sigma_pen[,i] <- Res$scale_pen
  Res_refit_conv[i] <- isTRUE(Res$refit_converged)
  Res_cl[i] <- Res$cl_num
  Res_sparse[,i] <- Res$sparse
  Res_logL[i] <- Res$logL
  Res_AIC[i] <- Res$AIC
  Res_BIC[i] <- Res$BIC
  Res_BICnom[i] <- Res$BIC_nom
  Res_dfeff[i] <- Res$df_eff
 }

All <- list(
 lambda=Lambda,
 shape = Res_gamma,
 scale=Res_sigma,
 cl_num = Res_cl,
 sparse = Res_sparse,
 logL = Res_logL,
 AIC = Res_AIC,
 BIC = Res_BIC,
 ## the nominal-df BIC, for comparison with results from before 2026-08-25
 BIC_nom = Res_BICnom,
 df_eff = Res_dfeff,
 converged = Res_conv,
 k_stable = Res_kstab,
 stopped_by = Res_stopby,
 weight_min = Res_wmin,
 criterion = criterion,
 refit = refit,
 refit_converged = Res_refit_conv
)

 opt <- which.min(if (criterion == "AIC") Res_AIC else Res_BIC)
 ## A lambda is only a problem if NEITHER exit fired: the residual test was not
 ## met AND the grouping was still moving when the iteration cap was reached.
 bad <- !(Res_conv | Res_kstab)
 if (any(bad))
   warning(sprintf("bic.extremeGFL: at %d of the %d lambda values the iteration cap was reached with the grouping still moving",
                   sum(bad), lambda_num))
 edges_zero <- matrix(edge_mat[Res_sparse[,opt] == 0, 1:2],ncol=2)
 g <- make_empty_graph(n = J, directed = FALSE)
 if (!is.null(edges_zero) && nrow(edges_zero) > 0) {
   g <- add_edges(g, as.vector(t(edges_zero)))
 }
group_new <- igraph::groups(components(g))

 Best <- list(
 shape = Res_gamma[,opt],
 scale=Res_sigma[,opt],
 cl_num = Res_cl[opt],
 sparse = Res_sparse[,opt],
 logL = Res_logL[opt],
 AIC = Res_AIC[opt],
 BIC = Res_BIC[opt],
 BIC_nom = Res_BICnom[opt],
 df_eff = Res_dfeff[opt],
 criterion = criterion,
 Group = group_new,
lambda= Lambda[opt],
 converged = Res_conv[opt],
 weight_min = Res_wmin[opt],
 ## TRUE means the criterion wanted the largest lambda on offer, i.e. it was held
 ## back by the "all SCAD weights are 1" cap rather than by an interior optimum
 at_cap = (opt == lambda_num),
 ## index of the selected lambda, so a caller can look up its stopped_by
 opt = opt
)

Result <- list(
All=All,
Best=Best
)

return(Result)

}


## ===========================================================================
## The public-facing layer.
##
## Three functions are what a user of the method needs: one to turn a data matrix
## into the objects the estimator works with, one to fit, and one to turn a fit
## into return levels with intervals. Everything above is the machinery, and the
## scripts that reproduce the paper call it directly.
## ===========================================================================


## ---------------------------------------------------------------------------
## extremeGFL_data: from a raw matrix to the exceedances.
##
## Dat is n x J -- rows time points, columns clusters, NA where a cluster has no
## observation at that time. The estimator needs two views of it.
##
##   X    a list of J vectors of excesses over the threshold, in decreasing
##        order. Lengths differ between clusters.
##   Y    an n x J matrix holding the same excesses in their original positions
##        and NA everywhere else. The effective sample size and the sandwich
##        variance need this one, because the dependence between clusters shows
##        itself in exceedances that fall at the same time point.
##
## The threshold is a modelling decision and this function does not make it. Give
## either a vector of thresholds w, or a vector of exceedance counts k, and not
## both. With k, the threshold of cluster j is its (k_j + 1)-th largest value and
## the excesses are taken over it less tie_adjust, the convention the application
## of the paper uses for data recorded to a coarse unit.
## ---------------------------------------------------------------------------
extremeGFL_data <- function(Dat, w = NULL, k = NULL, tie_adjust = 1e-06) {
  Dat <- as.matrix(Dat)
  J <- ncol(Dat); n <- nrow(Dat)

  if (is.null(w) && is.null(k))
    stop("Give either a threshold vector w or an exceedance count vector k.\n",
         "  The threshold is a modelling choice and extremeGFL does not make it.\n",
         "  As a starting point,\n",
         "    w <- apply(Dat, 2, quantile, probs = 0.9, na.rm = TRUE)\n",
         "  or\n",
         "    k <- rep(100, ncol(Dat))\n",
         "  and see the paper for how the choice was made there.", call. = FALSE)
  if (!is.null(w) && !is.null(k))
    stop("Give w or k, not both: the two would have to agree.", call. = FALSE)
  if (!is.null(w)) {
    if (length(w) == 1L) w <- rep(w, J)
    if (length(w) != J) stop("w must have one entry per column of Dat.", call. = FALSE)
  }
  if (!is.null(k)) {
    if (length(k) == 1L) k <- rep(as.integer(k), J)
    if (length(k) != J) stop("k must have one entry per column of Dat.", call. = FALSE)
  }

  X <- vector("list", J)
  threshold <- numeric(J)
  Y <- matrix(NA_real_, n, J)
  for (j in seq_len(J)) {
    y <- Dat[, j]
    ok <- which(!is.na(y))
    if (!length(ok)) stop(sprintf("column %d of Dat is entirely NA.", j), call. = FALSE)
    o <- ok[order(y[ok], decreasing = TRUE)]
    if (is.null(w)) {
      if (k[j] + 1L > length(o))
        stop(sprintf("column %d has %d observations, too few for k = %d.",
                     j, length(o), k[j]), call. = FALSE)
      thr <- y[o[k[j] + 1L]]
      idx <- o[seq_len(k[j])]
      ex <- y[idx] - (thr - tie_adjust)
    } else {
      thr <- w[j]
      idx <- o[y[o] > thr]
      if (!length(idx))
        stop(sprintf("column %d has no observation above w[%d].", j, j), call. = FALSE)
      ex <- y[idx] - thr
    }
    threshold[j] <- thr
    X[[j]] <- as.numeric(ex)
    Y[idx, j] <- as.numeric(ex)
  }
  names(X) <- colnames(Dat)
  structure(list(X = X, Y = Y, threshold = threshold, n0 = lengths(X),
                 n = n, J = J, by = if (is.null(w)) "count" else "threshold"),
            class = "extremeGFL_data")
}


## ---------------------------------------------------------------------------
## extremeGFL_fit: data and a graph in, a partition and estimates out.
##
## dat is what extremeGFL_data returned, or a raw matrix together with w or k.
## edge_mat is the two-column edge list of the graph. The pilot estimate is
## computed inside unless one is supplied. With lambda = NULL the criterion of
## the paper selects it over the grid; giving lambda fits that single value.
## Everything else is passed on to bic.extremeGFL or extremeGFL.
## ---------------------------------------------------------------------------
extremeGFL_fit <- function(dat, edge_mat, w = NULL, k = NULL,
                           lambda = NULL, lambda_num = 100,
                           penalty = c("scad", "lasso"),
                           gamma = NULL, sigma = NULL, ...) {
  penalty <- match.arg(penalty)
  if (!inherits(dat, "extremeGFL_data")) dat <- extremeGFL_data(dat, w = w, k = k)
  if (is.null(gamma) || is.null(sigma)) {
    marg <- gpd_cluster(dat$X)
    if (is.null(gamma)) gamma <- marg[, 1]
    if (is.null(sigma)) sigma <- marg[, 4]
  }
  if (is.null(lambda)) {
    res <- bic.extremeGFL(X = dat$X, gamma = gamma, sigma = sigma,
                          edge_mat = edge_mat, weight = gamma,
                          lambda_num = lambda_num, penalty = penalty,
                          Dat = dat$Y, ...)
    out <- res$Best
    out$path <- res$All
  } else {
    out <- extremeGFL(X = dat$X, gamma = gamma, sigma = sigma,
                      edge_mat = edge_mat, weight = gamma, lambda = lambda,
                      penalty = penalty, Dat = dat$Y, ...)
    out$path <- NULL
  }
  out$data <- dat
  out$pilot <- list(shape = gamma, scale = sigma)
  structure(out, class = "extremeGFL_fit")
}


## ---------------------------------------------------------------------------
## extremeGFL_return_level: the return level of every cluster, with the interval
## this method produces.
##
## The name is the method's and not gpd_*, because the interval is not the
## ordinary GPD one and does not become it on its own. What the grouping buys is
## a composite (independence) likelihood over the clusters of a group, so the
## interval is a composite-likelihood interval: the variance is the sandwich
## H^-1 J H^-1 rather than the inverse information, and the clusters of a group
## contribute far less than their count. Two things differ from the ordinary
## interval, and both were measured on the 996-site application
## (check_rl_reduction.R):
##
##   the variance of the pooled shape divides by the effective sample size of
##   the group, not by its number of exceedances -- the two differ by a median
##   factor of 1.57 and by up to 7.0;
##
##   the interval carries a shape-scale covariance term, which changes a
##   half-width by between 0.73 and 1.16.
##
## A group of one gets the model-based variance, (gamma+1)^2/n and no covariance
## term, which is the ordinary interval and is what the cluster-wise benchmark of
## the paper is. That is a branch and not the group formulae collapsing: J is
## built as sum_i s_i s_i' with no cross-time products, so for one cluster it is
## the White form and departs from the observed information only where
## Bartlett's second identity fails. It does depart -- on the application a lone
## site's effective size runs from 73 to 233 against 116 exceedances -- but
## check_single_sandwich.R shows that is noise, not misspecification: on exactly
## specified GPD data at n = 116 the same quantity already spans 71 to 198 with a
## median of 133. At this sample size an empirical J for a single cluster carries
## no usable information about H - J, and its median overstates the effective
## size by 14%, which would shorten the interval. So the sandwich is used where
## it measures something the model-based form cannot -- exceedances of different
## clusters falling on the same day -- and not otherwise.
##
## For an exceedance probability tau, the tau-th return level of cluster j is
##     R_j = w_j + sigma_j / (gamma (gamma + 1)) * ((xi_j/tau)^gamma - 1),
## with xi_j = n0_j/n the probability of exceeding the threshold and the limit
## w_j + sigma_j log(xi_j/tau) at gamma = 0. Some clusters have a shape estimate
## of exactly zero, so the level is computed by one function that takes that
## limit and the delta-method derivatives in gamma and in xi are taken
## numerically from it. The derivative in sigma is exact, (R - w)/sigma, the
## level being linear in sigma.
##
## The variance of the pooled shape uses the effective sample size of the group,
## not its number of exceedances, and the interval carries the shape-scale
## covariance term unless cross = FALSE. A cluster on its own pools nothing and
## keeps its own count and no covariance term.
##
## tau is per observation, not per year: for a 50-year level from 153 wet-season
## days a year, tau = 1/(153*50).
## ---------------------------------------------------------------------------
extremeGFL_return_level <- function(fit, tau, level = 0.95, cross = TRUE,
                                    shape = NULL, scale = NULL, groups = NULL,
                                    threshold = NULL, n0 = NULL, n = NULL,
                                    Y = NULL) {
  if (inherits(fit, "extremeGFL_fit")) {
    if (is.null(shape))     shape     <- fit$shape
    if (is.null(scale))     scale     <- fit$scale
    if (is.null(groups))    groups    <- fit$Group
    if (is.null(threshold)) threshold <- fit$data$threshold
    if (is.null(n0))        n0        <- fit$data$n0
    if (is.null(n))         n         <- fit$data$n
    if (is.null(Y))         Y         <- fit$data$Y
  }
  if (is.null(shape) || is.null(scale) || is.null(threshold) ||
      is.null(n0) || is.null(n))
    stop("supply a fit from extremeGFL_fit, or shape, scale, threshold, n0 and n.",
         call. = FALSE)
  J <- length(shape)
  if (is.null(groups)) groups <- as.list(seq_len(J))
  if (length(n0) == 1L) n0 <- rep(n0, J)
  if (length(threshold) == 1L) threshold <- rep(threshold, J)
  xi <- n0 / n
  z <- qnorm(1 - (1 - level) / 2)

  ## the level itself, stable at shape = 0
  Rf <- function(g, s, thr, t) {
    out <- numeric(length(g))
    zero <- abs(g) < 1e-08
    out[zero] <- thr[zero] + s[zero] * log(t[zero])
    gg <- g[!zero]
    out[!zero] <- thr[!zero] + s[!zero] / (gg * (gg + 1)) * (t[!zero]^gg - 1)
    out
  }

  RL <- lower <- upper <- neff <- numeric(J)
  gsize <- rep(1L, J)
  hg <- 1e-05; hx <- 1e-06
  for (A in groups) {
    m <- length(A)
    if (m == 1L) {
      nA_eff <- n0[A]
      cov_gs <- 0
    } else if (is.null(Y)) {
      ## Without the aligned matrix the effective sample size cannot be
      ## computed, and the number of exceedances stands in for it. That assumes
      ## the clusters are independent, which overstates the gain -- by a factor
      ## of six on the largest group of the application.
      warning("no aligned matrix Y: the shape variance of a group of ", m,
              " treats its clusters as independent, which understates it.",
              call. = FALSE)
      nA_eff <- sum(n0[A])
      cov_gs <- rep(0, m)
    } else {
      if (diff(range(shape[A])) > 1e-08)
        stop("the shapes within a group must be equal; group ",
             paste(utils::head(A, 3), collapse = ","),
             " has a spread of ", format(diff(range(shape[A]))),
             ". Pass the fitted (fused) shape, not the pilot estimate.",
             call. = FALSE)
      sw <- gpd_sandwich_group(Y, A, shape[A][1], scale[A])
      nA_eff <- sw$n_eff
      cov_gs <- if (cross) sw$cov_gs else rep(0, m)
    }
    g <- shape[A]; s <- scale[A]; thr <- threshold[A]; x <- xi[A]
    t0 <- x / tau
    Rl <- Rf(g, s, thr, t0)
    Rg <- (Rf(g + hg, s, thr, t0) - Rf(g - hg, s, thr, t0)) / (2 * hg)
    Rs <- (Rl - thr) / s
    Rx <- (Rf(g, s, thr, (x + hx) / tau) - Rf(g, s, thr, (x - hx) / tau)) / (2 * hx)
    v <- Rg^2 * (g + 1)^2 / nA_eff +
      s^2 * Rs^2 * pmax(2 * g + 1, 1e-03) / n0[A] +
      Rx^2 * x * (1 - x) / n
    v <- pmax(v + 2 * Rg * Rs * cov_gs, 1e-12)
    RL[A] <- Rl
    lower[A] <- Rl - z * sqrt(v)
    upper[A] <- Rl + z * sqrt(v)
    neff[A] <- nA_eff
    gsize[A] <- m
  }
  data.frame(cluster = seq_len(J), shape = shape, scale = scale,
             threshold = threshold, RL = RL, lower = lower, upper = upper,
             n_eff = neff, group_size = gsize)
}
