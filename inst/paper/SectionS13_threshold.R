# ----------
## Paper: Structural grouping of extreme value models via graph fused lasso
## Topic: Sensitivity to the threshold, Section S1.3 of Supplementary file
## Results:
# 1. SupFigure6_threshold.pdf (S1.3), made by S13_threshold_figure()
# 2. S13_threshold_summary.csv, the averages behind the figure
##----------

## SimulationSectionS13Threshold has the following arguments.
# m: expected numbers of exceedances per cluster, one run for each
# n, Monte, SEED, rho, cores: as in SimulationSectionS13
# out: the directory for the results
#
## The data are generated exactly as in SectionS13.R, with the true threshold
## w0 = qnorm(0.95) and the same seeds, so every m sees the SAME datasets. Only
## the threshold used to FIT the model changes. It is fixed, not estimated: the
## true (1 - m/n)-quantile of the marginal distribution of each cluster.
##
##   m >  120  the threshold is below w0. The exceedances include values from the
##             normal body, so the GPD is only an approximation.
##   m =  120  the threshold is w0, the setting of SectionS13.R.
##   m <  120  the threshold is above w0 and differs by cluster. The GPD is exact
##             and there are only fewer exceedances.
##
## Every replicate is saved on its own as soon as it is done, and a rerun skips
## the replicates already saved, so an interrupted run can simply be restarted.
## Delete the parts_m* directories before changing n, SEED or rho.
##
library(extremeGFL)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork)
})


## Analysis threshold of each cluster: the true (1 - m/n)-quantile.
S13t_threshold <- function(m, n, gamma, sigma, w0 = qnorm(0.95))
{
  q <- 1 - m / n
  p0 <- pnorm(w0)
  if (q <= p0) return(rep(qnorm(q), length(gamma)))
  r <- (q - p0) / (1 - p0)
  tail <- ifelse(abs(gamma) > 1e-12,
                 sigma / (gamma * (gamma + 1)) * ((1 - r)^(-gamma) - 1),
                 -sigma * log(1 - r))
  w0 + tail
}

## Return level and its delta-method interval, the formula of SectionS13.R, for
## one cluster (nA_eff = n_j, cov_gs = 0) or one group (nA_eff and cov_gs from
## gpd_sandwich_group).
S13t_interval <- function(thr, gam, sig, n0, n, period, nA_eff, cov_gs)
{
  ## element by element when needed: the cluster-wise fit can return a shape of
  ## exactly 0, which needs the gamma = 0 branch
  if (length(gam) > 1 && length(nA_eff) == length(gam) &&
      any(abs(gam) <= 1e-6) && any(abs(gam) > 1e-6)) {
    out <- matrix(NA_real_, length(gam), 3,
                  dimnames = list(NULL, c("RL", "lower", "upper")))
    for (i in seq_along(gam))
      out[i, ] <- S13t_interval(thr[i], gam[i], sig[i], n0[i], n, period, nA_eff[i],
                                if (length(cov_gs) > 1) cov_gs[i] else cov_gs)
    return(out)
  }
  h <- 1e-06
  ex_rate <- n0 / n
  if (max(abs(gam)) > 1e-6) {
    f  <- function(g, rate) thr + sig / (g * (g + 1)) * ((period * rate)^g - 1)
    RL <- f(gam, ex_rate)
    R_g <- (f(gam + h, ex_rate) - f(gam - h, ex_rate)) / (2 * h)
    R_s <- 1 / (gam * (gam + 1)) * ((period * ex_rate)^gam - 1)
    R_w <- (f(gam, ex_rate + h) - f(gam, ex_rate - h)) / (2 * h)
    v <- R_g^2 * (gam + 1)^2 / nA_eff + sig^2 * R_s^2 * pmax(2 * gam + 1, 1e-03) / n0 +
         R_w^2 * ex_rate * (1 - ex_rate) / n
    v <- pmax(v + 2 * R_g * R_s * cov_gs, 1e-12)
  } else {
    RL <- thr + sig * log(period * ex_rate)
    R_s <- log(period * ex_rate)
    R_w <- sig / ex_rate
    v <- sig^2 * R_s^2 * pmax(2 * gam + 1, 1e-03) / n0 + R_w^2 * ex_rate * (1 - ex_rate) / n
  }
  cbind(RL = RL, lower = RL - qnorm(0.975) * sqrt(v), upper = RL + qnorm(0.975) * sqrt(v))
}

## One Monte-Carlo replicate. The columns of the result are
##   1 shape, cluster-wise            2 shape, GFL
##   3 squared error, cluster-wise    4 squared error, GFL
##   5 coverage, cluster-wise         6 coverage, GFL
##   7 length ratio GFL / cluster-wise
##   8 lambdas stopped by the iteration cap   9 whether the selected one was
##  10 selected grid position        11 number of groups
##  12 groups across a sign change   13 number of exceedances
S13t_one_rep <- function(seed, n, J, gamma, sigma, rho, period, edge_mat, thr,
                         weight_prob = 0.96, weight_prob_min = 0.01, scad_a = 3.7)
{
  set.seed(seed)
  simu <- simu_data2(n, qnorm(0.95), gamma, sigma, rho = rho, period = 2 * n)
  rl <- simu$rl

  ## X is the sorted excess of each cluster; DataTime keeps the time alignment,
  ## with NA on a day the cluster did not exceed. See SectionS13.R.
  X <- list()
  DataTime <- matrix(NA_real_, n, J)
  for (j in 1:J) {
    y <- simu$Data[, j]
    idx <- which(y > thr[j])
    X[[j]] <- sort(y[idx] - thr[j], decreasing = TRUE)
    DataTime[idx, j] <- y[idx] - thr[j]
  }
  n0 <- lengths(X)

  marginal <- gpd_cluster(X)
  gamma_ini <- marginal[, 1]
  sigma_ini <- marginal[, 4]
  cw <- S13t_interval(thr, gamma_ini, sigma_ini, n0, n, period, n0, 0)

  fit <- bic.extremeGFL(X = X, gamma_ini, sigma_ini, edge_mat, gamma_ini, lambda_num = 10,
                        weight_prob = weight_prob, weight_prob_min = weight_prob_min,
                        scad_a = scad_a, Dat = DataTime)
  gamma_est <- fit$Best$shape
  sigma_est <- fit$Best$scale
  Group <- fit$Best$Group

  group <- matrix(0, J, 3)
  for (A in Group) {
    if (length(A) == 1) {
      nA_eff <- n0[A]; cov_gs <- 0
    } else {
      sw <- gpd_sandwich_group(DataTime, A, gamma_est[A][1], sigma_est[A])
      nA_eff <- sw$n_eff; cov_gs <- sw$cov_gs
    }
    group[A, ] <- S13t_interval(thr[A], gamma_est[A], sigma_est[A], n0[A], n, period,
                                nA_eff, cov_gs)
  }

  result <- matrix(NA, J, 13)
  result[, 1] <- gamma_ini
  result[, 2] <- gamma_est
  result[, 3] <- (gamma_ini - gamma)^2
  result[, 4] <- (gamma_est - gamma)^2
  result[, 5] <- as.numeric(cw[, 2] < rl & cw[, 3] > rl)
  result[, 6] <- as.numeric(group[, 2] < rl & group[, 3] > rl)
  result[, 7] <- (group[, 3] - group[, 2]) / (cw[, 3] - cw[, 2])
  result[, 8] <- sum(fit$All$stopped_by == 0)
  result[, 9] <- as.numeric(fit$All$stopped_by[fit$Best$opt] == 0)
  result[, 10] <- fit$Best$opt
  result[, 11] <- length(Group)
  result[, 12] <- sum(vapply(Group, function(A) length(unique(sign(gamma[A]))) > 1, logical(1)))
  result[, 13] <- n0
  result
}

S13t_run_and_save <- function(seed, partdir, ...)
{
  saveRDS(S13t_one_rep(seed, ...), file.path(partdir, sprintf("rep_%d.rds", seed)))
  seed
}

## The design of SectionS13.R: the true parameters and the graph.
S13t_design <- function(J = 1100)
{
  gamma_true <- c(0.30, 0.25, 0.20, -0.20, -0.15, 0.32, 0.05, -0.18, -0.13, -0.08, 0.35)
  block <- ceiling(seq_len(J) / 100)
  step  <- (((seq_len(J) - 1) %% 100) %/% 20) + 1
  edge_mat <- do.call(rbind, lapply(1:(J - 4), function(j) cbind(j, j + 1:4)))
  dimnames(edge_mat) <- NULL
  list(gamma = gamma_true[block], sigma = seq(40, 20, length = 5)[step], edge_mat = edge_mat)
}

## Main function
SimulationSectionS13Threshold <- function(m = c(80, 100, 120, 140, 160), n = 2400,
                                          Monte = 1000, SEED = 1, rho = 0.9, cores = 1,
                                          out = "S13_threshold")
{
  J <- 1100
  des <- S13t_design(J)
  period <- 2 * n
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  out <- normalizePath(out, winslash = "/")

  ## The seeds of SectionS13.R with Monte = 1000. A smaller Monte takes the first
  ## ones, so a short run is a subset of the full run.
  set.seed(SEED)
  seeds <- sample.int(.Machine$integer.max, max(1000, Monte))[seq_len(Monte)]

  if (cores > 1) {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl))
    wd <- getwd()
    parallel::clusterExport(cl, "wd", envir = environment())
    parallel::clusterExport(cl, c("S13t_interval", "S13t_one_rep"),
                            envir = environment(SimulationSectionS13Threshold))
    invisible(parallel::clusterEvalQ(cl, {
      setwd(wd)
      base <- Sys.getenv("TMPDIR"); if (!nzchar(base)) base <- tempdir()
      td <- file.path(base, paste0("gflw", Sys.getpid()))
      dir.create(td, showWarnings = FALSE, recursive = TRUE)
      Sys.setenv(TMPDIR = td, TMP = td, TEMP = td)
      library(extremeGFL)
      NULL
    }))
  }

  for (mm in m) {
    thr <- S13t_threshold(mm, n, des$gamma, des$sigma)
    partdir <- file.path(out, sprintf("parts_m%d", mm))
    dir.create(partdir, showWarnings = FALSE)
    partfile <- file.path(partdir, sprintf("rep_%d.rds", seeds))
    todo <- seeds[!file.exists(partfile)]
    cat(sprintf("m = %d: threshold in [%.3f, %.3f], %d replicates saved, %d to run\n",
                mm, min(thr), max(thr), Monte - length(todo), length(todo)))
    if (length(todo) > 0) {
      a <- list(partdir = partdir, n = n, J = J, gamma = des$gamma, sigma = des$sigma,
                rho = rho, period = period, edge_mat = des$edge_mat, thr = thr)
      if (cores > 1) {
        do.call(parallel::clusterApplyLB, c(list(cl, todo, S13t_run_and_save), a))
      } else {
        for (s in todo) do.call(S13t_run_and_save, c(list(s), a))
      }
    }
    res <- array(NA, dim = c(J, 13, Monte))
    for (r in seq_len(Monte)) res[, , r] <- readRDS(partfile[r])
    saveRDS(list(res = res, m = mm, n = n, thr = thr, gamma = des$gamma,
                 sigma = des$sigma, Monte = Monte),
            file.path(out, sprintf("S13_thr%d.rds", mm)))
  }
  S13_threshold_figure(out, m)
}

## The figure and its averages, from the saved results. Each cluster's value is
## first averaged over the replicates; a box is the distribution over the 1100
## clusters and the cross is their arithmetic mean. The two ratios are on a log
## scale because the values at m = 160 are larger by orders of magnitude.
S13_threshold_figure <- function(out = "S13_threshold", m = c(80, 100, 120, 140, 160))
{
  rows <- list(); summ <- list()
  for (mm in sort(m)) {
    o <- readRDS(file.path(out, sprintf("S13_thr%d.rds", mm))); r <- o$res
    mse <- rowMeans(r[, 4, , drop = FALSE]) / rowMeans(r[, 3, , drop = FALSE])
    cvc <- rowMeans(r[, 5, , drop = FALSE])
    cvg <- rowMeans(r[, 6, , drop = FALSE])
    len <- rowMeans(r[, 7, , drop = FALSE])
    rows[[length(rows) + 1]] <- data.frame(m = mm, lab = sprintf("%d\n(%.3f)", mm, 1 - mm / o$n),
                                           mse = mse, cov_cw = cvc, cov_gfl = cvg, len = len)
    summ[[length(summ) + 1]] <- data.frame(
      m = mm, Monte = o$Monte, mse_ratio_mean = mean(mse), mse_ratio_median = median(mse),
      cov_cw = mean(cvc), cov_gfl = mean(cvg), len_mean = mean(len), len_median = median(len),
      groups = mean(r[1, 11, ]), cap_at_opt = sum(r[1, 9, ]))
  }
  d <- do.call(rbind, rows)
  s <- do.call(rbind, summ)
  d$lab <- factor(d$lab, levels = unique(d$lab))
  print(s, digits = 3, row.names = FALSE)
  write.csv(s, file.path(out, "S13_threshold_summary.csv"), row.names = FALSE)

  xl <- xlab("Expected number of exceedances m (quantile)")
  th <- theme_bw() + theme(plot.title = element_text(size = 18, face = "bold"),
                           axis.title = element_text(size = 13),
                           axis.text = element_text(size = 11),
                           legend.text = element_text(size = 12),
                           legend.title = element_blank())
  at <- which(levels(d$lab) == sprintf("%d\n(%.3f)", 120, 1 - 120 / 2400))
  vline <- if (length(at)) geom_vline(xintercept = at, linetype = 3, colour = "grey40") else NULL

  brk <- c(0.01, 0.1, 1, 10, 100, 1000, 10000)
  logy <- scale_y_log10(breaks = brk, labels = format(brk, scientific = FALSE,
                                                      drop0trailing = TRUE, trim = TRUE))
  ## on a log10 scale ggplot summarises log10 values, so go back to the original
  ## scale for the arithmetic mean
  amean <- function(z) log10(mean(10^z))
  ratio_panel <- function(v, title) {
    dd <- data.frame(lab = d$lab, v = d[[v]])
    ggplot(dd, aes(x = lab, y = v)) + vline +
      geom_boxplot(outlier.size = 0.6) +
      stat_summary(fun = amean, geom = "point", shape = 4, size = 3, colour = "red") +
      geom_hline(yintercept = 1, linetype = 2) + logy + xl +
      ylab(paste(title, "(log scale)")) + ggtitle(title) + th
  }
  dc <- rbind(data.frame(lab = d$lab, method = "cluster-wise", cov = d$cov_cw),
              data.frame(lab = d$lab, method = "proposed", cov = d$cov_gfl))
  dc$method <- factor(dc$method, levels = c("cluster-wise", "proposed"))
  g2 <- ggplot(dc, aes(x = lab, y = cov, fill = method)) + vline +
    geom_boxplot(outlier.size = 0.6, position = position_dodge(0.8), width = 0.7) +
    stat_summary(aes(group = method), fun = mean, geom = "point", shape = 4, size = 3,
                 position = position_dodge(0.8)) +
    geom_hline(yintercept = 0.95, linetype = 2) +
    scale_fill_manual(values = c("cluster-wise" = "grey85", "proposed" = "tomato")) +
    xl + ylab("Coverage probability") + ggtitle("Coverage probability of CI") + th +
    theme(legend.position = "inside", legend.position.inside = c(0.01, 0.01),
          legend.justification = c(0, 0),
          legend.background = element_rect(colour = "black"))

  pdf(file.path(out, "SupFigure6_threshold.pdf"), width = 14, height = 5)
  print(ratio_panel("mse", "Ratio of MSE") | g2 | ratio_panel("len", "Ratio of length of CI"))
  invisible(dev.off())
  invisible(s)
}
