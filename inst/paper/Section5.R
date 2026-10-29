# ----------
## Paper: Structural grouping of extreme value models via graph fused lasso
## Topic: Simulation in Section 5
## Objective: MSE of shape parameter and confidence interval of return level
## Results：
# 1. Figure 1 in Section 5 (created by pdf function of R)
# 2. Figure 2 in Section 5 (created by pdf function of R)
##R version: R version 4.5.0
##R tools version: Rtools4.5
##----------
## SimulationSection5 has the following arguments.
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
S5_one_rep <- function(seed, n, J, gamma, sigma, rho, period, edge_mat,
                       weight_prob = 0.96, weight_prob_min = 0.50, scad_a = 3.7)
{
set.seed(seed)

#Generation of data (Rcpp code)
#function "simu_data" generates fully GPD samples
#threshold equals zero

simu <- simu_data(n,gamma,sigma,rho=rho,period=period)

## The threshold is zero and every observation is an excess, so extremeGFL_data
## with w = 0 is the whole data preparation. It returns two views of the sample:
## dat$X, the sorted list of excesses the GPD fit works on, and dat$Y, the raw
## matrix with its TIME ALIGNMENT intact, which the dependence-robust variance
## needs. Sorting is only for the fit, which does not care about the order.
dat <- extremeGFL_data(simu$Data, w = rep(0,J))

rl <- simu$rl #true return level with period

##Cluster-wise estimator (Rcpp code)
marginal <- gpd_cluster(dat$X)
gamma_ini <- marginal[,1] #cluster-wise estimator of shape parameter
sigma_ini <- marginal[,4] #cluster-wise estimator of scale parameter


#Proposed Graph Fused Lasso
## lambda is on the scale of |gamma~_j - gamma~_k| (the penalty is multiplied by n
## inside the solver), so a*lambda is directly comparable with the pilot
## differences. Leaving the range at its default runs the path up to
## lambda = max_e |gamma~_j - gamma~_k|, the point where every SCAD weight reaches
## 1 and the screening of Section 3.2 stops separating edges: the conservative
## stopping rule. Pass weight_prob < 1 for a steadier, tighter cap.
##
## Both ends of the grid are quantiles of the pilot differences. 0.99/0.01 put
## only 1 of the 10 points where the screening actually works (within-cluster
## edges at weight 1, boundary edges at weight 0); 0.85/0.50 puts 6.6 of 10 there
## and still leaves 3 points in the plain fused lasso regime for comparison.
## Measured on 5 seeds, _scratch/DESIGN_2026-09-08.md section 3. Arguments, not
## constants, so that the choice is recorded with the run. Chosen on 100 paired
## replicates: 0.96 beats 0.85 by 0.055 in MSE ratio (0.149 vs 0.204, better in
## 90 of 100). scad_a stays at Fan & Li's 3.7; a = 2.2 is better by 0.0063 (69 of
## 100), too small to be worth defending a departure from the convention. See
## _scratch/refit/M100_2026-09-08.md.
##
## The pilot estimate is passed rather than left to extremeGFL_fit to compute,
## because the cluster-wise estimator is also one of the two things compared and
## fitting it twice would be waste.
fit <- extremeGFL_fit(dat, edge_mat, lambda_num=10,
                      gamma=gamma_ini, sigma=sigma_ini,
                      weight_prob=weight_prob, weight_prob_min=weight_prob_min,
                      scad_a=scad_a)

#Estimated return level and confidence interval by Graph Fused Lasso
## One call. tau is the exceedance probability per observation, so the level of
## the period used by simu_data is tau = 1/period. Inside, the shape variance of
## a group divides by the sandwich effective sample size rather than by the
## number of exceedances, and the interval carries the shape-scale covariance
## term, which is NOT zero under dependence even though the parameterisation is
## orthogonal: the within-cluster block of H vanishes in expectation, but
## J_{gamma,sigma_j} collects the score covariances with the OTHER clusters of the
## group. Measured on this design the implied correlations run from -0.50 to
## +0.26. A group of one pools nothing, so it keeps the model-based count and no
## cross term, which is the interval of Theorem 1 as stated. See the header of
## extremeGFL_return_level in extremeGFL.R.
rl_est <- extremeGFL_return_level(fit, tau = 1/period)

result <- matrix(NA,J,12) #array for result in each MonteCarlo iteration

#Cluster-wise and Graph fused lasso estimator
result[,1] <- gamma_ini
result[,2] <- fit$shape

#MSE of cluster-wise and graph fused lasso estimator
result[,3] <- abs(gamma_ini-gamma)^2
result[,4] <- abs(fit$shape-gamma)^2

#Coverage of Confidence Interval of Return Level
result[,5] <- ifelse((marginal[,6] < rl) & (marginal[,7] > rl),1,0)
result[,6] <- ifelse((rl_est$lower < rl) & (rl_est$upper > rl),1,0)

#Ratio of length of Confidence Interval
result[,7] <- abs(rl_est$upper - rl_est$lower)/abs(marginal[,7] - marginal[,6])

#Convergence diagnostics for this replicate
## The ADMM has three ways out: Boyd's two-residual test, the grouping rule, or
## the iteration cap. Only the last is a problem, and only if it happens at the
## lambda the criterion goes on to select -- at any other lambda it cannot affect
## the reported estimate. Recording both makes that checkable after the fact
## instead of leaving a bare "N of the 10 lambda values" warning that parallel
## workers do not even relay back.
## These are per-replicate scalars, repeated down the column so that result_final
## stays rectangular. The analysis and figure code reads columns 1-7 only.
result[,8] <- sum(fit$path$stopped_by == 0)
result[,9] <- as.numeric(fit$path$stopped_by[fit$opt] == 0)

## Where on the grid the criterion landed, how coarse the chosen partition is,
## and whether it made the one mistake the screening exists to prevent. The four
## true boundaries of this design are exactly the four sign changes of gamma, so
## a group holding clusters of both signs has fused across a real boundary; a
## group merely spanning two blocks of the same sign is the intended behaviour
## (the six same-sign steps are 0.05 and pooling them is what buys the variance).
result[,10] <- fit$opt
result[,11] <- length(fit$Group)
result[,12] <- sum(vapply(fit$Group,
                          function(A) length(unique(sign(gamma[A]))) > 1,
                          logical(1)))


result
}

## Main objective funcition
SimulationSection5 <- function(n=120,Monte=1000,SEED=1,rho=0.9,cores=1,
                               weight_prob=0.96,weight_prob_min=0.50,scad_a=3.7)
{
set.seed(SEED)

#Number of cluster in Simulation
J <- 1100

#True shape and scale parameter in Simulation
## Five boundaries of 0.23-0.47 and within-plateau steps of 0.05, replacing the
## monotone staircase of 2026-09-07 and earlier. Under that staircase every step
## was 0.05, which is half the pilot error sd of 0.107, so the SCAD screening
## variable |gamma~_j - gamma~_k| carried no information about the boundaries
## (AUC 0.578) and the penalty acted as a plain fused lasso; here the AUC is
## 0.967. Block 11 is 0.35, not 0.30, so that no two non-adjacent blocks share a
## value: an exact tie 1000 clusters apart is nearly independent, so joining them
## would help rather than hurt, which is the opposite of what Section S1.2 shows.
##
## Block 7 is 0.05, so that the boundary 6->7 is a jump of 0.27 that does NOT
## change the sign of gamma. Without it every boundary of the design would be a
## sign change of gamma, and the results could be read as the method detecting
## sign flips rather than boundaries. The negative plateau cannot supply such a
## boundary: below -0.20 the estimates fall past Smith's (1985) -0.5 regularity
## boundary, so the largest same-sign jump available there is 0.20.
## Measured over 100 replicates (2026-09-08): the 0.27 same-sign boundary is
## broken in 94 of 100, at a cost of 0.005 in the MSE ratio relative to the
## design without it. See _scratch/DESIGN_2026-09-08.md and
## _scratch/refit/M100_2026-09-08.md.
gamma_true <- c(0.30, 0.25, 0.20, -0.20, -0.15, 0.32, 0.05, -0.18, -0.13, -0.08, 0.35)
Sig_pos <- seq(40,20,length=5)
## No block has gamma = 0 in this design, so Sig_zero is never used; it is kept
## because the loop below still carries the gamma = 0 branch, which the earlier
## design (block 7 = 0) needed.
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
  cat("Monte", m, "/", Monte, "  ", format(Sys.time(), "%H:%M:%S"), "\n")
  reps[[m]] <- S5_one_rep(seeds[m], n, J, gamma, sigma, rho, period, edge_mat,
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

 ## Load balancing is not optional here: replicate times differ by a factor of
 ## about seven (measured 49 s to 379 s at Monte = 10), so a static split leaves
 ## one worker holding all the slow datasets while the rest idle.
 reps <- parallel::clusterApplyLB(cl, seeds, S5_one_rep,
                                  n = n, J = J, gamma = gamma, sigma = sigma,
                                  rho = rho, period = period, edge_mat = edge_mat,
                                  weight_prob = weight_prob,
                                  weight_prob_min = weight_prob_min,
                                  scad_a = scad_a)
}

result_final <- array(NA, dim = c(J, 12, Monte))
for (m in 1:Monte) result_final[,,m] <- reps[[m]]


### Figure creates
### Figure 1 in Section 5
### Overall behavior and MSE of shape parameter


saveRDS(result_final, file = "Simulation_S5.rds") #save as rds

## The figures are drawn by a function of their own so that they can be redrawn
## from the saved array without running the simulation again: Monte = 1000 takes
## over three hours and a change to an axis should not cost that.
S5_figures(result_final, gamma, J)

}


## ---------------------------------------------------------------------------
## Figure 1 and Figure 2 of Section 5, from a J x 12 x Monte array.
##   Simulation : the array, as saved in Simulation_S5.rds
##   gamma      : the true shape parameter of every cluster
## ---------------------------------------------------------------------------
S5_figures <- function(Simulation, gamma, J = dim(Simulation)[1])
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

pdf("Figure1.pdf",width = 15, height = 6)
print(g1 | g2)
dev.off()

### Figure 2 in Section 5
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

## The view covers the 99th percentile of the clusters and always the reference
## value 1, rather than the whole range of the data. The shape parameter is
## fitted inside a bounded region and the return level depends on it
## exponentially, so a sample carrying an excess far beyond the design can put a
## cluster orders of magnitude above the rest and flatten the other 1099 into a
## line. coord_cartesian clips the VIEW and keeps every point in the data, unlike
## ylim, which would drop them silently. The number left off the scale is printed
## and belongs in the caption.
ytop <- max(1.1, quantile(lenCI$len, 0.99, names = FALSE))
off  <- sum(lenCI$len > ytop)
if (off > 0) cat(sprintf("Figure 2, right panel: %d of %d clusters above %.2f (max %.4g)\n",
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

pdf("Figure2.pdf",width = 15, height = 6)
print(g3 | g4)
dev.off()

dev.new()
print(g1|g2)
dev.new()
print(g3|g4)

}

##demo
#SimulationSection5(n=120,Monte=1000,SEED=1)



