# ----------
## Paper: Structural grouping of extreme value models via graph fused lasso
## Topic: Simulation in Section S1.3 of Supplementary file
## Objective: Results: MSE of shape parameter and confidence interval of return level
## Results：
# 1. Figure 5 in Section S1.3 (maked by pdf function of R)
# 2. Figure 6 in Section S1.3 (maked by pdf function of R)
##R version: R version 4.5.0
##R tools version: Rtools4.5
##----------

## SimulationSectionS13 has the following arguments.
# n: sample size
# Monte: Iteration time in Monte Carlo simulation
# SEED: seed value for simulation
# rho: cross-cluster dependence of the generated data. The reported settings
#      are rho = 0, 0.5 and 0.9; 0.9 is the default.
#
library(extremeGFL)
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(patchwork)
})


## ---------------------------------------------------------------------------
## One Monte-Carlo replicate.
##
## Factored out of the loop so that the replicates can be run in parallel. It is
## defined at the top level on purpose: its environment is then the global one,
## so sending it to a worker does not drag the caller's frame (which holds the
## cluster object itself) along with it.
##
## Each replicate is seeded individually from SEED, so the result does NOT depend
## on how many cores are used -- cores = 1 and cores = 24 give the same numbers.
## Note that this changes the random stream relative to the earlier sequential
## version, which drew every replicate from one continuing stream.
## ---------------------------------------------------------------------------
S13_one_rep <- function(seed, n, J, gamma, sigma, rho, period, edge_mat,
                       weight_prob = 0.96, weight_prob_min = 0.01, scad_a = 3.7)
{
set.seed(seed)

#Generation of data (Rcpp code)
w <- qnorm(0.95) #threshold  
simu <- simu_data2(n,w,gamma,sigma,rho=rho,period=2*n)

Data2 <- simu$Data

#function "sim_data2" generates mixed model with Normal and GPD
#threshold is set as qnorm(0.95)

#Data set of threshold exceedances
##
## Two views of the same exceedances, as everywhere else in this package.
##
## X is the sorted excess of each cluster, which the GPD likelihood works on and
## which does not care about the order.
##
## DataTime keeps the TIME ALIGNMENT that the dependence-robust variance needs:
## the excess on a day the cluster exceeded, NA on a day it did not. The NA is
## not a missing value, it is a structural zero -- gpd_sandwich_group gives such
## a day no score and no information, which is right, because what makes two
## clusters dependent is exceeding on the SAME day.
##
## This is the only setting in the paper with a threshold above zero. Section 5,
## S1.1 and S1.2 all use a threshold of zero, so for them every observation is an
## excess and simu$Data is already this matrix. Until 2026-10-29 this file passed
## simu$Data too, which here is wrong twice over: the threshold is never
## subtracted, and 95% of the 2400 rows of a cluster are not exceedances at all.
## The sandwich then ran past its failure budget and fell back to the model-based
## count over all 2400 rows, so a group of 20 clusters holding 2575 exceedances
## was handed an effective sample size of 48000 rather than 1105 -- a factor of
## 43. Since the shape term of the return-level interval is divided by it, the
## interval was far too short wherever that term dominates, which is the
## heavy-tailed clusters; they lost 0.086 of coverage while the light-tailed ones,
## where the scale term carries half the variance, still gained.
## Measured in _scratch/refit/check_s13_neff.R.
X <- list()
threshold <- rep(w,J)
DataTime <- matrix(NA_real_, n, J)
for(j in 1:J)
{
y <- Data2[,j]
idx <- which(y>w) #the days this cluster exceeded
X[[j]] <- sort(y[idx]-w, decreasing=TRUE) #threshold excess
DataTime[idx,j] <- y[idx]-w
}

n0 <- lengths(X) #number of excess for each cluster

rl <- simu$rl #true return level with period

##Cluster-wise estimator (Rcpp code)
marginal <- gpd_cluster(X)
gamma_ini <- marginal[,1] #cluster-wise estimator of shape parameter
sigma_ini <- marginal[,4] #cluster-wise estimator of scale parameter

## Cluster-wise interval of the return level (corrected 2026-12-16).
## gpd_cluster() sees only the excesses, so its own interval (marginal[,6:7]) is
## that of the EXCESS with threshold 0, exceedance rate 1 and period 2n: it lacks
## the threshold w and the variance of the exceedance rate. Section 5, S1.1 and
## S1.2 use a threshold of 0 and every observation is an excess, so there the two
## agree; here they do not. Until 2026-12-16 this file compared the GFL interval
## with marginal[,6:7], which gave a cluster-wise coverage of 0.825 instead of
## 0.837 and a length ratio of 0.662 instead of 0.659 (Monte = 1000).
## The interval below is the GFL formula further down applied to a cluster on
## its own (model-based n_j, no covariance term), so that the two methods differ
## only in the estimates. It goes cluster by cluster because the cluster-wise fit
## can return a shape of exactly 0, which needs the gamma = 0 branch.
## Checked against _scratch/refit/monte1000/S13_threshold_sweep.R (m = 120).
cw_ci <- matrix(NA_real_, J, 2)
for(j in 1:J)
{
g <- gamma_ini[j]; s <- sigma_ini[j]; r <- n0[j]/n; hh <- 1e-06
if(abs(g) > 1e-6){
 f <- function(gg, rate) w + s/(gg*(gg+1))*((period*rate)^gg-1)
 RLj <- f(g, r)
 R_g <- (f(g+hh, r) - f(g-hh, r))/(2*hh)
 R_s <- 1/(g*(g+1))*((period*r)^g-1)
 R_w <- (f(g, r+hh) - f(g, r-hh))/(2*hh)
 v <- R_g^2*(g+1)^2/n0[j] + s^2*R_s^2*max(2*g+1, 1e-03)/n0[j] + R_w^2*r*(1-r)/n
}else{
 RLj <- w + s*log(period*r)
 R_s <- log(period*r)
 R_w <- s/r
 v <- s^2*R_s^2*max(2*g+1, 1e-03)/n0[j] + R_w^2*r*(1-r)/n
}
v <- max(v, 1e-12)
cw_ci[j,] <- RLj + c(-1,1)*qnorm(0.975)*sqrt(v)
}

#Proposed Graph Fused Lasso (Rcpp code)
## lambda is on the scale of the unnormalised negative log-likelihood; see Section5.R.
## NOTE: here the exceedance counts n_j VARY across clusters (threshold w), so the
## effective scale differs from Section 5 and the grid may need recalibrating.
fit <- bic.extremeGFL(X=X,gamma_ini,sigma_ini,edge_mat,gamma_ini,lambda_num=10,
                      ## both ends of the grid are quantiles of the pilot
                      ## differences; settled on 100 replicates of Section 5
                      ## (_scratch/refit/M100_2026-09-08.md)
                      weight_prob=weight_prob, weight_prob_min=weight_prob_min,
                      scad_a=scad_a,
                      ## the raw, time-aligned matrix: the effective-df BIC needs it
                      Dat=DataTime)

#Estimator of shape and scale parameter by Graph Fused Lasso
gamma_est <- fit$Best$shape
sigma_est <- fit$Best$scale

#New cluster by Graph Fused Lasso
Group <- fit$Best$Group

Group_num <- length(Group)
group <- matrix(0,J,3)
colnames(group) <- c("RL","lower","upper")

#Estimated return level and condidence interval by Graph Fused Lasso 
h <- 1e-06
ex_rate <- n0/n
for(j in 1:Group_num)
{
A <- Group[[j]]

## Dependence-robust (sandwich / Godambe) sample size for the pooled shape.
## gpd_neff_group builds the full sandwich over (gamma, sigma_1, ..., sigma_m) of
## the group, so it accounts both for the dependence between clusters sharing a
## group and for the fact that the scale parameters are estimated. Only the SHAPE
## term needs this: each sigma_j is estimated from cluster j alone, so its own
## variance is unaffected. A cluster on its own pools nothing and keeps the
## model-based sample size.
## The same sandwich also gives Cov(gamma_hat, sigma_hat_j), which is not zero
## under dependence even though the parameterisation is orthogonal; see the
## comment in Section5.R.
if(length(A) == 1){
 nA_eff <- n0[A]
 cov_gs <- 0
}else{
 sw <- gpd_sandwich_group(DataTime, A, gamma_est[A][1], sigma_est[A])
 nA_eff <- sw$n_eff
 cov_gs <- sw$cov_gs
}
if(max(abs(gamma_est[A]))>1e-6){
RL <- threshold[A] +sigma_est[A]/(gamma_est[A]*(gamma_est[A]+1))*((period*ex_rate[A])^(gamma_est[A])-1)

#Delta method for shape
RL_gamma_plus  <- threshold[A] + sigma_est[A]/( (gamma_est[A]+h)*(gamma_est[A]+h+1) ) * ((period*ex_rate[A])^(gamma_est[A]+h)-1)
RL_gamma_minus <- threshold[A] + sigma_est[A]/( (gamma_est[A]-h)*(gamma_est[A]-h+1) ) * ((period*ex_rate[A])^(gamma_est[A]-h)-1)
R_gammaA <- (RL_gamma_plus - RL_gamma_minus) / (2 * h)

#Delta method for scale
R_sigA <-  1/(gamma_est[A]*(gamma_est[A]+1))*((period*ex_rate[A])^(gamma_est[A])-1)

#Delta method for excess
RL_w_plus <- threshold[A]+sigma_est[A]/(gamma_est[A]*(gamma_est[A]+1))*((period*(ex_rate[A]+h))^(gamma_est[A])-1)
RL_w_minus <- threshold[A]+sigma_est[A]/(gamma_est[A]*(gamma_est[A]+1))*((period*(ex_rate[A]-h))^(gamma_est[A])-1)
R_wA <- (RL_w_plus-RL_w_minus)/(2*h)

R_sdA <- abs(R_gammaA)^2*(gamma_est[A]+1)^2/nA_eff+sigma_est[A]^2*abs(R_sigA)^2*max((2*gamma_est[A]+1),1e-03)/n0[A]+abs(R_wA)^2*ex_rate[A]*(1-ex_rate[A])/n
## the covariance term of the delta method; see Section5.R
R_sdA <- pmax(R_sdA + 2*R_gammaA*R_sigA*cov_gs, 1e-12)
}else{
RL <- sigma_est[A]*log(period*ex_rate[A])
R_sigA <- log(period*ex_rate[A])
R_wA <- sigma_est[A]/ex_rate[A]

R_sdA <- sigma_est[A]^2*abs(R_sigA)^2*max((2*gamma_est[A]+1),1e-03)/n0[A]+abs(R_wA)^2*ex_rate[A]*(1-ex_rate[A])/n

}

lower <- RL - qnorm(0.975)*sqrt(R_sdA)
upper <- RL + qnorm(0.975)*sqrt(R_sdA)


group[A,1] <- RL
group[A,2] <- lower
group[A,3] <- upper
}

result <- matrix(NA,J,12) #array for result in each MonteCarlo iteration

#Cluster-wise and Graph fused lasso estimator
result[,1] <- gamma_ini
result[,2] <- gamma_est

#MSE of cluster-wise and graph fused lasso estimator
result[,3] <- abs(gamma_ini-gamma)^2 
result[,4] <- abs(gamma_est-gamma)^2

#Coverage of Confidence Interval of Return Level
result[,5] <- ifelse((cw_ci[,1] < rl) & (cw_ci[,2] > rl),1,0)
result[,6] <- ifelse((group[,2] < rl) & (group[,3] > rl),1,0)

#Ratio of length of Confidence Interval
result[,7] <- abs(group[,3] -group[,2])/abs(cw_ci[,2] -cw_ci[,1])

#Convergence diagnostics for this replicate
## The ADMM has three ways out: Boyd's two-residual test, the grouping rule, or
## the iteration cap. Only the last is a problem, and only if it happens at the
## lambda the criterion goes on to select -- at any other lambda it cannot affect
## the reported estimate. Recording both makes that checkable after the fact
## instead of leaving a bare "N of the 10 lambda values" warning that parallel
## workers do not even relay back.
## These are per-replicate scalars, repeated down the column so that result_final
## stays rectangular. The analysis and figure code reads columns 1-7 only.
result[,8] <- sum(fit$All$stopped_by == 0)
result[,9] <- as.numeric(fit$All$stopped_by[fit$Best$opt] == 0)

## grid position of the selection, the number of groups, and whether the
## partition fused across a sign change of gamma; see Section5.R
result[,10] <- fit$Best$opt
result[,11] <- Group_num
result[,12] <- sum(vapply(Group,
                          function(A) length(unique(sign(gamma[A]))) > 1,
                          logical(1)))

result
}

## Main objective funcition
## The lower end of the lambda grid is 0.01 here and 0.50 in the other three
## settings. With 0.50 the criterion selects the FIRST of the ten grid points in
## this setting, so the grid, and not the criterion, is what fixes the amount of
## fusing; 0.01 puts the selected value at an interior point (8 of 10 on the two
## seeds measured) and gives both a better MSE ratio (0.200 against 0.278) and a
## coverage at or above the cluster-wise one. The exceedance counts n_j vary here
## because the threshold is fixed, which changes the scale of the pilot
## differences the quantiles of the grid are taken from; the other three settings
## have a common n_j and do not need the wider grid.
## See _scratch/refit/SUPPLEMENTARY_2026-09-08.md.
SimulationSectionS13 <- function(n=2400,Monte=1000,SEED=1,rho=0.9,cores=1,
                               weight_prob=0.96,weight_prob_min=0.01,scad_a=3.7)
{
set.seed(SEED)

#Number of cluster in Simulation
J <- 1100

#True shape and scale parameter in Simulation
## The design of 2026-09-08, shared with Section 5. The monotone staircase used
## before had every step equal to 0.05, half the pilot error sd, so the SCAD
## screening variable |gamma~_j - gamma~_k| carried no information about the
## boundaries and the penalty acted as a plain fused lasso. Block 7 is 0.05 so
## that one boundary is a large jump that does NOT change the sign of gamma.
## See _scratch/DESIGN_2026-09-08.md and _scratch/refit/M100_2026-09-08.md.
gamma_true <- c(0.30, 0.25, 0.20, -0.20, -0.15, 0.32, 0.05, -0.18, -0.13, -0.08, 0.35)
Sig_pos <- seq(40,20,length=5)
Sig_zero <- 30
Sig_neg <- seq(40,20,length=5)

gamma <- numeric(J) #true shape parameter
sigma <- numeric(J) #true scale parameter

for(j in 1:J)
{
k <- ceiling(j/100)
h <- (( (j - 1) %% 100 ) %/% 20 ) + 1
gamma[j] <- gamma_true[k]
if(gamma[j]> 1e-05){sigma[j] <- Sig_pos[h]}
if(gamma[j]< -(1e-05)){sigma[j] <- Sig_neg[h]}
if(abs(gamma[j]) < 1e-05)
{
gamma[j] <- 0
sigma[j] <- Sig_zero
}
}

# True period for return level
period <- 2*n

#Specified edge of graph for Graph Fused Lasso in Simulation 

## Edges (j,j+1), (j,j+2), (j,j+3), (j,j+4) for j = 1,...,J-4, as stated in
## Section 5 of the paper. This gives 4*(J-4) = 4384 edges for J = 1100.
edge_mat <- NULL
for(j in 1:(J-4))
{
edge_mat <- rbind(edge_mat,c(j,j+1))
edge_mat <- rbind(edge_mat,c(j,j+2))
edge_mat <- rbind(edge_mat,c(j,j+3))
edge_mat <- rbind(edge_mat,c(j,j+4))
}

###

## Per-replicate seeds, drawn once from SEED. The design above consumes no
## randomness, so this is the same as drawing them immediately after set.seed.
seeds <- sample.int(.Machine$integer.max, Monte)

if (cores <= 1) {

 reps <- vector("list", Monte)
 for (m in 1:Monte) {
  cat("Monte", m, "/", Monte, "  ", format(Sys.time(), "%H:%M:%S"), "
")
  reps[[m]] <- S13_one_rep(seeds[m], n, J, gamma, sigma, rho, period, edge_mat,
                          weight_prob, weight_prob_min, scad_a)
  if (m %% 50 == 0) gc()
 }

} else {

 ## Each worker needs its OWN build directory: sourceCpp() writes a fresh shared
 ## library every session, and several workers writing into one temp directory
 ## collide. TMPDIR is honoured when set, which on Windows it has to be -- see
 ## the note on long paths in README.txt.
 cl <- parallel::makeCluster(cores, outfile = "")
 on.exit(parallel::stopCluster(cl), add = TRUE)
 wd <- getwd()
 parallel::clusterExport(cl, "wd", envir = environment())
 parallel::clusterEvalQ(cl, {
  setwd(wd)
  base <- Sys.getenv("TMPDIR"); if (!nzchar(base)) base <- tempdir()
  td <- file.path(base, paste0("gflw", Sys.getpid()))
  dir.create(td, showWarnings = FALSE, recursive = TRUE)
  Sys.setenv(TMPDIR = td, TMP = td, TEMP = td)
  library(extremeGFL)
  NULL
 })

 ## Load balancing is not optional: replicate times differ by a factor of about
 ## seven, so a static split leaves one worker holding all the slow datasets.
 reps <- parallel::clusterApplyLB(cl, seeds, S13_one_rep,
                                  n = n, J = J, gamma = gamma, sigma = sigma,
                                  rho = rho, period = period, edge_mat = edge_mat,
                                  weight_prob = weight_prob,
                                  weight_prob_min = weight_prob_min,
                                  scad_a = scad_a)
}

result_final <- array(NA, dim = c(J, 12, Monte))
for (m in 1:Monte) result_final[,,m] <- reps[[m]]


### Figure Making
### Figure 5 of Supplementary file (Section S1)
### Overall behavior and MSE of shape parameter


saveRDS(result_final, file = "Simulation_S13.rds") #save as rds

## The figures are drawn by a function of their own so that they can be redrawn
## from the saved array without running the simulation again.
S13_figures(result_final, gamma, J)

}


## ---------------------------------------------------------------------------
## Figures 5 and 6 of Supplement S1.3, from a J x 12 x Monte array.
## ---------------------------------------------------------------------------
S13_figures <- function(Simulation, gamma, J = dim(Simulation)[1])
{
BoxRes <- matrix(0,J,8)
colnames(BoxRes) <- c(
"ID",
"true",
"CW0.05",
"CW0.5",
"CW0.95",
"GFL0.05",
"GFL0.5",
"GFL0.95"
)

BoxRes[,1] <- 1:J
BoxRes[,2] <- gamma
for(j in 1:J)
{
BoxRes[j,c(3,4,5)] <- quantile(Simulation[j,1,],probs=c(0.05,0.5,0.95))
BoxRes[j,c(6,7,8)] <- quantile(Simulation[j,2,],probs=c(0.05,0.5,0.95))
}

BoxRes <- data.frame(BoxRes)
colnames(BoxRes) <- c("id","true","cw_low","cw_med","cw_up","gr_low","gr_med","gr_up")

g1 <- ggplot(data=BoxRes)+
  geom_line(aes(x=id, y=cw_med, color="cluster-wise"))+
  geom_line(aes(x=id, y=cw_low, color="cluster-wise"), linetype=2)+
  geom_line(aes(x=id, y=cw_up, color="cluster-wise"), linetype=2)+
  geom_line(aes(x=id, y=gr_med, color="proposed"))+
  geom_line(aes(x=id, y=gr_low, color="proposed"), linetype=2)+
  geom_line(aes(x=id, y=gr_up, color="proposed"), linetype=2)+
  geom_line(aes(x=id, y=true, color="true"))+
  xlab("ID of Cluster")+
  ylab("Shape parameter")+
  ggtitle("Estimator of shape parameter")+
  theme_bw()+
  ylim(-0.5, 0.6)+
  scale_color_manual(
    name = NULL,
    values = c("cluster-wise" = "black", "proposed" = "red", "true" = "blue"),
    breaks = c("cluster-wise", "proposed", "true")
  ) +
  theme(
    plot.title = element_text(size = 25, face = "bold"),  
    axis.title = element_text(size = 20),
    axis.title.x = element_text(size = 20), 
    axis.title.y = element_text(size = 20), 
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 14),
    legend.position = "inside",             
    legend.position.inside = c(1, 1), #top-right
    legend.justification = c(1, 1),       #top-right
    legend.background = element_rect(fill = "white", color = "black"),
    legend.margin = margin(6, 6, 6, 6)
  )


##MSE
## columns 3 and 4 already hold the squared errors |gamma_hat - gamma|^2,
## so they must not be squared again here.
MSE_CW<- rowMeans(Simulation[,3,])
MSE_GFL <- rowMeans(Simulation[,4,])

MSE <- data.table(
ID=1:J,
ratio=MSE_GFL/MSE_CW
)

g2 <- ggplot(data=MSE)+
geom_point(aes(x=ID,y=ratio))+
  geom_hline(yintercept = 1)+
  xlab("ID of Cluster")+
  ylab("Ratio of MSE")+
  ggtitle("Ratio of MSE")+
  theme_bw()+
ylim(min(MSE$ratio), max(MSE$ratio))+
theme(
    plot.title = element_text(size = 25, face = "bold"),  
    axis.title = element_text(size = 20),
    axis.title.x = element_text(size = 20), 
    axis.title.y = element_text(size = 20), 
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 14)
  )

pdf("SupFigure5.pdf",width = 15, height = 6)
print(g1 | g2)
dev.off()

### Figure 6 of Supplementary file (Section S1)
### Coverage Probability of Confidence Interval of Return Level
### Ratio of length of Confidence Interval

#Coverage Probability of Confidence Interval from Cluster-wise and Graph fused lasso estimator
coverage_CW <-  rowMeans(Simulation[,5,], na.rm = TRUE)
coverage_GFL <- rowMeans(Simulation[,6,], na.rm = TRUE)
coverage_rl <- data.frame(ID=1:1100,CW=coverage_CW, GFL=coverage_GFL)

g3 <- ggplot(data=coverage_rl)+
geom_point(aes(x=ID,y=CW))+
geom_point(aes(x=ID,y=GFL),col=2)+
ylim(min(coverage_rl$CW, coverage_rl$GFL),
max(coverage_rl$CW, coverage_rl$GFL,0.95))+
 xlab("ID of cluster")+
 ylab("Coverage Probability")+
ggtitle("Coverage Probability of CI")+
  theme_bw()+
geom_hline(yintercept=0.95,linetype=2)+
theme(
    plot.title = element_text(size = 25, face = "bold"),  
    axis.title = element_text(size = 20),
    axis.title.x = element_text(size = 20), 
    axis.title.y = element_text(size = 20), 
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 14)
  )


#Ratio of length of confidence interval

len <- rowMeans(Simulation[,7,],na.rm=TRUE)
lenCI =data.frame(ID=1:J, len=len)

## The view is clipped; see the note in Section5.R.
ytop <- max(1.1, quantile(lenCI$len, 0.99, names = FALSE))
off  <- sum(lenCI$len > ytop)
if (off > 0) cat(sprintf("SupFigure6, right panel: %d of %d clusters above %.2f (max %.4g)\n",
                         off, J, ytop, max(lenCI$len)))

g4 <- ggplot(data=lenCI)+
geom_point(aes(x=ID,y=len))+
 coord_cartesian(ylim=c(min(lenCI$len), ytop))+
 xlab("ID of cluster")+
 ylab("Ratio of length of CI")+
  theme_bw()+
ggtitle("Ratio of Length of CI")+
geom_hline(yintercept=1,linetype=2)+
theme(
    plot.title = element_text(size = 25, face = "bold"),  
    axis.title = element_text(size = 20),
    axis.title.x = element_text(size = 20), 
    axis.title.y = element_text(size = 20), 
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 14)
  )

pdf("SupFigure6.pdf",width = 15, height = 6)
print(g3 | g4)
dev.off()

dev.new()
print(g1|g2)
dev.new()
print(g3|g4)

}

##demo
#SimulationSectionS13(n=2400,Monte=100,SEED=1)




