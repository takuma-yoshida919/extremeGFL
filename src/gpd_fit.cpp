#include <Rcpp.h>
#include <algorithm>
using namespace Rcpp;

// ---------------------------------------------------------------------------
// Per-observation score of the shape parameter, returned as an n x J matrix that
// PRESERVES the time alignment across clusters (so Dat must be the raw n x J data
// matrix, not the column-wise sorted one).
//
// It is the ingredient of the dependence-robust (sandwich / Godambe) variance of
// a pooled shape parameter:
//     Var(gamma_A) = J / H^2,   H = n_A/(gamma+1)^2,   J = sum_i ( sum_{j in A} s_ij )^2
// Under cross-cluster independence J = H and this reduces to (gamma+1)^2/n_A, the
// model-based formula. Central differences are used so that the gamma ~ 0 region
// needs no separate series expansion.
// ---------------------------------------------------------------------------
// An observation beyond the upper endpoint has density zero, so the log density
// is -Inf. Clamping z at a small positive number instead (as this did until
// 2026-09-07) turns the infeasible region into a shallow valley that an optimiser
// can settle in -- the same defect that was fixed in
// GraphFusedLasso.cpp::logdens_gs, which this is now identical to.
static inline double gpd_logdens(double y, double g, double s) {
  if (s <= 0.0) return R_NegInf;
  if (std::fabs(g) < 1e-10) return -std::log(s) - y / s;
  double z = 1.0 + g * (g + 1.0) * y / s;
  if (z <= 0.0) return R_NegInf;
  return std::log(g + 1.0) - std::log(s) - (1.0 / g + 1.0) * std::log(z);
}

// [[Rcpp::export]]
NumericMatrix gpd_score_gamma(NumericMatrix Dat, NumericVector gamma, NumericVector sigma) {
  int n = Dat.nrow(), J = Dat.ncol();
  NumericMatrix out(n, J);
  const double d = 1e-5;
  for (int j = 0; j < J; ++j) {
    double gj = gamma[j], sj = sigma[j];
    for (int i = 0; i < n; ++i) {
      const double p = gpd_logdens(Dat(i, j), gj + d, sj);
      const double m = gpd_logdens(Dat(i, j), gj - d, sj);
      out(i, j) = (R_finite(p) && R_finite(m)) ? (p - m) / (2.0 * d) : NA_REAL;
    }
  }
  return out;
}


// ---------------------------------------------------------------------------
// Effective sample size of a pooled shape parameter, from the FULL sandwich over
// theta = (gamma, sigma_1, ..., sigma_m): the m clusters of one group share gamma
// but keep their own scale.
//
//     Var(theta_hat) = H^{-1} J H^{-1},     n_A^eff = (gamma+1)^2 / Var[1,1]
//
// J = sum_i s_i s_i' with s_i the score at time point i, so the cross-cluster
// dependence enters through the off-diagonal of J. H is the observed information;
// because the likelihood is additive over clusters and each sigma_k belongs to a
// single cluster, H has arrow structure
//     H = [ H_gg   h' ;  h   diag(D) ],
// whose inverse has first row (1, -h'/D) / (H_gg - sum_k h_k^2/D_k). Only that row
// is needed, so the cost is O(m^2) and no matrix is ever formed or factorised.
//
// Dat must be the raw n x J data matrix (NOT column-wise sorted) so that row i is
// the same time point in every cluster. A holds the 1-based cluster indices of the
// group; sigma_A the corresponding scale estimates.
// ---------------------------------------------------------------------------
// The covariance of the pooled shape with each scale of the group is returned
// alongside, because it does not vanish under dependence: the parameterisation
// is orthogonal, so the within-cluster block of H is zero in expectation, but
// J_{gamma,sigma_j} collects Cov(U_k^gamma, U_j^sigma) over the OTHER clusters
// k != j of the group. Measured on the Section 5 design at rho = 0.9, the
// implied correlations run from -0.50 to +0.26, and the return-level interval
// changes by up to 18% when the resulting cross term is included.
//
// For the arrow-structured H this costs nothing extra. Writing t_i for the first
// row of H^{-1} applied to the score of time point i (which the variance already
// needs), b_k = H_{gamma,sigma_k} and D_k = H_{sigma_k,sigma_k},
//     [H^{-1} J H^{-1}]_{1,k+1} = ( sum_i t_i S_{i,sigma_k} - b_k sum_i t_i^2 ) / D_k.
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
List gpd_sandwich_group(NumericMatrix Dat, IntegerVector A, double gamma, NumericVector sigma_A) {
  int n = Dat.nrow(), m = A.size();
  double nA = (double)(n * m);
  NumericVector cov0(m > 0 ? m : 1, 0.0);
  // every early return reports the model-based count and no cross term, which
  // reduces the interval to the one used before 2026-09-08
  List fallback = List::create(_["n_eff"] = nA, _["cov_gs"] = cov0,
                               _["ok"] = false);
  if (m < 1) return fallback;

  const double hg = 1e-5;
  std::vector<double> Sg(n, 0.0);                 // score for gamma, per time point
  std::vector< std::vector<double> > Ss(m, std::vector<double>(n, 0.0));  // per sigma_k
  double H_gg = 0.0;
  std::vector<double> hvec(m, 0.0), Dvec(m, 0.0);
  // gpd_logdens returns -Inf outside the support, so a perturbed evaluation can
  // be undefined for an observation sitting on the upper endpoint -- which is
  // exactly where sigma lands when it is pinned to its support floor. Those
  // observations are dropped from the numerical derivatives; if too many are,
  // the sandwich is not trustworthy and the model-based count is returned.
  long skipped = 0;

  for (int k = 0; k < m; ++k) {
    int col = A[k] - 1;
    double s = sigma_A[k];
    double hs = 1e-5 * std::max(1.0, std::fabs(s));
    for (int i = 0; i < n; ++i) {
      double y = Dat(i, col);
      // NA marks a day on which this cluster did not exceed its threshold. Its
      // score contribution is zero and its information contribution is zero, so
      // it is left out of both sums; it is NOT a numerical failure and does not
      // count towards the budget below.
      if (ISNAN(y)) continue;
      double f00 = gpd_logdens(y, gamma, s);
      double fp0 = gpd_logdens(y, gamma + hg, s), fm0 = gpd_logdens(y, gamma - hg, s);
      double f0p = gpd_logdens(y, gamma, s + hs), f0m = gpd_logdens(y, gamma, s - hs);
      double fpp = gpd_logdens(y, gamma + hg, s + hs), fpm = gpd_logdens(y, gamma + hg, s - hs);
      double fmp = gpd_logdens(y, gamma - hg, s + hs), fmm = gpd_logdens(y, gamma - hg, s - hs);
      if (!R_finite(f00) || !R_finite(fp0) || !R_finite(fm0) ||
          !R_finite(f0p) || !R_finite(f0m) || !R_finite(fpp) ||
          !R_finite(fpm) || !R_finite(fmp) || !R_finite(fmm)) { ++skipped; continue; }
      Sg[i]    += (fp0 - fm0) / (2.0 * hg);
      Ss[k][i]  = (f0p - f0m) / (2.0 * hs);
      // observed information = -(second derivative of the log-likelihood)
      H_gg    -= (fp0 - 2.0 * f00 + fm0) / (hg * hg);
      Dvec[k] -= (f0p - 2.0 * f00 + f0m) / (hs * hs);
      hvec[k] -= (fpp - fpm - fmp + fmm) / (4.0 * hg * hs);
    }
  }

  // more than 1% of the evaluations undefined: fall back rather than report a
  // sandwich built from a mutilated information matrix. The budget counts only
  // the observations that exist, so that a matrix with structural NA is judged
  // on its exceedances and not on its holes.
  long present = 0;
  for (int k = 0; k < m; ++k) {
    int col = A[k] - 1;
    for (int i = 0; i < n; ++i) if (!ISNAN(Dat(i, col))) ++present;
  }
  if (present <= 0) return fallback;
  if ((double)skipped > 0.01 * (double)present) return fallback;

  // first row of H^{-1} via the Schur complement of the arrow matrix
  double schur = H_gg;
  for (int k = 0; k < m; ++k) {
    if (!(Dvec[k] > 0) || !R_finite(Dvec[k])) return fallback;   // fall back if degenerate
    schur -= hvec[k] * hvec[k] / Dvec[k];
  }
  if (!(schur > 0) || !R_finite(schur)) return fallback;

  std::vector<double> row(m + 1);
  row[0] = 1.0 / schur;
  for (int k = 0; k < m; ++k) row[k + 1] = -hvec[k] / (Dvec[k] * schur);

  // Var[1,1] = row' J row  with J = sum_i s_i s_i' , computed as sum_i (row's_i)^2
  double var = 0.0;
  for (int i = 0; i < n; ++i) {
    double t = row[0] * Sg[i];
    for (int k = 0; k < m; ++k) t += row[k + 1] * Ss[k][i];
    var += t * t;
  }
  if (!(var > 0) || !R_finite(var)) return fallback;

  // Cov(gamma_hat, sigma_hat_k) for each cluster of the group. tsig[k] is
  // sum_i t_i S_{i,sigma_k}; t_i is recomputed rather than stored because the
  // loop above only needed its square.
  NumericVector cov_gs(m);
  std::vector<double> tsig(m, 0.0);
  for (int i = 0; i < n; ++i) {
    double t = row[0] * Sg[i];
    for (int k = 0; k < m; ++k) t += row[k + 1] * Ss[k][i];
    for (int k = 0; k < m; ++k) tsig[k] += t * Ss[k][i];
  }
  for (int k = 0; k < m; ++k) cov_gs[k] = (tsig[k] - hvec[k] * var) / Dvec[k];

  return List::create(_["n_eff"] = (gamma + 1.0) * (gamma + 1.0) / var,
                      _["cov_gs"] = cov_gs,
                      _["ok"] = true);
}


// The effective sample size alone, for callers that do not need the covariance
// (the criterion of Section 3.3). Kept so that the BIC path is unchanged.
// [[Rcpp::export]]
double gpd_neff_group(NumericMatrix Dat, IntegerVector A, double gamma, NumericVector sigma_A) {
  List r = gpd_sandwich_group(Dat, A, gamma, sigma_A);
  return as<double>(r["n_eff"]);
}


// [[Rcpp::export]]
double gpd_loglik(NumericVector x, double gamma, double sigma) {
  int n = x.size();
  double loglik = 0.0;
  double mean = 0.0;
  for(int i =0;i<n; i++){ mean +=x[i];}
  mean = mean/n;
  if(fabs(gamma)>1 || fabs(sigma)>10*mean){
  loglik=-100000;
  }else{
  for (int i = 0; i < n; i++) {
    double z = 1.0 + gamma*(gamma+1) * x[i] / sigma;
    if (z > 0){
    if (fabs(gamma) < 1e-6) {
      loglik += -log(sigma) - x[i] / sigma;
    } else {
      loglik += log(gamma+1.0)-log(sigma) - (1.0/gamma + 1.0) * log(z);
    }
   }else{
    // Outside the support the density is zero and the likelihood is -Inf, not a
    // finite penalty. Adding -10000 per offending observation ranked infeasible
    // parameters by how many observations they violated, which has no likelihood
    // meaning and let the gamma grid search below settle on one of them.
    return R_NegInf;
   }
  }
 }
  return loglik;
}

// [[Rcpp::export]]
NumericVector gpd_grad(NumericVector x, double gamma,double sigma){

 int n = x.size();
 double grad_gamma = 0.0;
 double grad_sigma =0.0;
 for(int i=0; i<n; i++){
  double z = 1.0 + gamma*(gamma+1) * x[i] / sigma;
  if(z>0)
  {
    grad_gamma += 1.0/(gamma+1.0) +1.0/(gamma*gamma)*log(z) - (1.0/gamma + 1.0) * (2.0*gamma+1.0)*x[i]/(sigma*z);
    grad_sigma += -1.0/sigma + (1.0/gamma + 1.0) * gamma*(gamma+1.0) * x[i] /(sigma*sigma*z);
  }
 }
 NumericVector res(2);
 res[0] = grad_gamma;
 res[1] = grad_sigma;
 return res;
}


// [[Rcpp::export]]
NumericVector gpd_mle(NumericVector x, double gamma,double sigma){

if(fabs(gamma)>0.5){gamma = gamma/fabs(gamma)*0.4;}
int iter_max = 10000;
double alpha_gamma=0.01, alpha_sigma=0.01;
double gamma_hat=gamma, sigma_hat=sigma;

NumericVector prev_grad(2),new_grad(2);
double gamma_new,sigma_new;
double prev_grad_gamma,prev_grad_sigma,new_grad_gamma,new_grad_sigma;
double tol=1e-06;

for(int t=0; t < iter_max; t++){
 prev_grad = gpd_grad(x,gamma_hat,sigma_hat);
 prev_grad_gamma = prev_grad[0];
 prev_grad_sigma = prev_grad[1];
 gamma_new = gamma_hat - alpha_gamma *prev_grad_gamma;
 sigma_new = sigma_hat - alpha_sigma *prev_grad_sigma;
  
 new_grad = gpd_grad(x,gamma_new,sigma_new);
 new_grad_gamma = new_grad[0];
 new_grad_sigma = new_grad[1];

 alpha_gamma = 1/((new_grad_gamma-prev_grad_gamma)/(gamma_new-gamma_hat+1e-08));
 alpha_sigma = 1/((new_grad_sigma-prev_grad_sigma)/(sigma_new-sigma_hat + 1e-08));

 if (std::max(fabs(new_grad_gamma), fabs(new_grad_sigma)) < tol) break;

 gamma_hat = gamma_new;
 sigma_hat = sigma_new;
}

 NumericVector res(2);
 res[0] = gamma_hat;
 res[1] = sigma_hat;
 return res;
}


// [[Rcpp::export]]
NumericVector gpd_simplefit(NumericVector x, int k_ = NA_INTEGER, double period=NA_REAL){

 int n = x.size();
 int k;
 // Threshold w that the exceedances are measured from. The return level is
 // R(tau) = w + sigma/(gamma*(gamma+1)) * ((period*ex_rate)^gamma - 1),
 // so w must be exactly the value subtracted when building "excess".
 double threshold;
 NumericVector excess;
  if(k_ != NA_INTEGER) {
    k = k_;
    // x is sorted in decreasing order, so x[k] is the (k+1)-th largest value:
    // the largest observation that is NOT kept as an exceedance.
    threshold = x[k] - 1e-08;
    excess = NumericVector(k);
    for(int i = 0; i < k; i++) {
    excess[i] = x[i] - threshold;
    }
   }else {
    // No k supplied: x is already a vector of exceedances over a zero threshold
    // (this is how Section5.R and SectionS11-S13.R call gpd_cluster).
    k = n;
    threshold = 0.0;
    excess = x;
  }

  if( k < 30) {
    Rcpp::warning("There are fewer than 30 threshold exceedances, which may lead to unstable estimation.");
  }
 if(k > n){
  Rcpp::warning("k should be smaller than n");
 }
 
  double gamma_hat, sigma_hat;
  double mean_ex=0.0;
  for(int i=0;i<k;i++){
   mean_ex +=excess[i];
  }
  mean_ex = mean_ex/k;
  sigma_hat=mean_ex;
  double low = -0.3;
   double upp = 0.3;
   int step=100;
   NumericVector gamma_vec(step), LL_vec(step);
   double gamma_cal,LL;
   for(int ss=0;ss<step; ss++){
    gamma_cal = low+(upp-low)*ss/step;
    LL = gpd_loglik(excess,gamma_cal,sigma_hat);
    gamma_vec[ss] = gamma_cal;
    LL_vec[ss] = LL;
    }
    
   IntegerVector indices = seq(0, step-1);
   std::sort(indices.begin(), indices.end(), [&](int i, int j){ return LL_vec[i] > LL_vec[j]; });
  
   NumericVector gamma_sorted(step);
   NumericVector LL_sorted(step);
   for(int i=0; i<step; i++){
     gamma_sorted[i] = gamma_vec[indices[i]];
     LL_sorted[i] = LL_vec[indices[i]];
    }
  
  gamma_hat=gamma_sorted[0];
  NumericVector fit = gpd_mle(excess,gamma_hat,sigma_hat);
  double gamma_new = fit[0];
  double sigma_new = fit[1];
  double cond = gpd_loglik(excess,gamma_new,sigma_new);
  int s=0;
  while(cond < LL_sorted[s]){
   gamma_hat = gamma_sorted[s+1];
   fit = gpd_mle(excess,gamma_hat,sigma_hat);
   gamma_new = fit[0];
   sigma_new = fit[1];
   cond = gpd_loglik(excess,gamma_new,sigma_new);
   s +=1;
   if(s>50){break;}
  }
  if(fabs(gamma_new)<1){
  gamma_hat=gamma_new;
  sigma_hat=sigma_new;
  }else{
   gamma_hat = gamma_sorted[0];
   sigma_hat = sigma_hat*(1-gamma_hat*gamma_hat);
  }
  double gamma_upper = gamma_hat+1.96*(gamma_hat+1.0)/sqrt(k);
  double gamma_lower = gamma_hat-1.96*(gamma_hat+1.0)/sqrt(k);

 
  if(R_IsNA(period)) period = 2.0*n;
  double ex_rate = static_cast<double>(k)/n;
  double rl,rl_gamma_plus, rl_gamma_minus,rl_grad_gamma,rl_grad_sigma, rl_w_plus, rl_w_minus, rl_grad_w, var, upper,lower;
  double h=1e-06;
  if(fabs(gamma_hat)>1e-06){
   rl = threshold + sigma_hat/((gamma_hat+1.0)*gamma_hat)*(pow(period*ex_rate,gamma_hat)-1);
   rl_gamma_plus = threshold + sigma_hat/((gamma_hat+h+1.0)*(gamma_hat+h))*(pow(period*ex_rate,gamma_hat+h)-1);
   rl_gamma_minus = threshold + sigma_hat/((gamma_hat-h+1.0)*(gamma_hat-h))*(pow(period*ex_rate,gamma_hat-h)-1);
   rl_grad_gamma = (rl_gamma_plus-rl_gamma_minus)/(2.0*h);

   rl_grad_sigma = 1/((gamma_hat+1.0)*gamma_hat)*(pow(period*ex_rate,gamma_hat)-1);

   if(k_ != NA_INTEGER) {
   rl_w_plus = threshold + sigma_hat/((gamma_hat+1.0)*gamma_hat)*(pow(period*(ex_rate+h),gamma_hat)-1);
   rl_w_minus = threshold + sigma_hat/((gamma_hat+1.0)*gamma_hat)*(pow(period*(ex_rate-h),gamma_hat)-1);
   rl_grad_w = (rl_w_plus-rl_w_minus)/(2.0*h);
   }else{
   rl_grad_w =0.0;
   }
   // (2*gamma+1) is the variance factor of the scale estimator; it turns negative
   // once gamma_hat < -0.5 and then sqrt(var) is NaN. Section5.R guards the same
   // factor with max(., 1e-03), so guard it here too.
   double sig_fac = 2.0*gamma_hat + 1.0;
   if(sig_fac < 1e-03) sig_fac = 1e-03;
   var = (rl_grad_gamma*rl_grad_gamma)*(gamma_hat+1)*(gamma_hat+1)/k + rl_grad_sigma*rl_grad_sigma*sigma_hat*sigma_hat*sig_fac/k + rl_grad_w*rl_grad_w*ex_rate*(1-ex_rate)/n;
   upper = rl + 1.96*sqrt(var);
   lower = rl - 1.96*sqrt(var);
   }else{
    rl = threshold + sigma_hat*log(period*ex_rate);
    rl_grad_sigma = log(period*ex_rate);
    if(k_ != NA_INTEGER){
    rl_grad_w = sigma_hat/ex_rate;
    }else{
    rl_grad_w=0.0;
    }
    var = rl_grad_sigma*rl_grad_sigma*sigma_hat*sigma_hat/k +rl_grad_w*rl_grad_w*ex_rate*(1-ex_rate)/n;; 
    upper = rl + 1.96*sqrt(var);
    lower = rl - 1.96*sqrt(var);
  }
 

  
  NumericVector res = NumericVector::create(
  gamma_hat,gamma_lower,gamma_upper,sigma_hat,rl,lower,upper);
  res.names() = CharacterVector::create("shape", "shape_CI_lower", "shape_CI_upper","scale","return_level","rl_CI_lower","rl_CI_upper");
  return res;
}



// [[Rcpp::export]]
double gpd_qq(NumericVector x, int k, double gamma, double sigma){

 std::sort(x.begin(), x.end(), std::greater<double>());
 NumericVector excess(k), p(k), Q(k);
 double loss=0.0;
  for(int i = 0; i < k; i++) {
    excess[i] = x[i] - (x[k]-1e-08);
    p[i] = (i+1.0)/(k+1.0);  
    Q[i] = sigma/((gamma+1)*gamma)*(pow(p[i],-gamma)-1); 
    loss += pow(std::log(excess[i])-std::log(Q[i]),2);
}
 return loss/static_cast<double>(k);  
}



// [[Rcpp::export]]
List gpd_fit(NumericVector x){

 std::sort(x.begin(), x.end(), std::greater<double>());
 int n=x.size();
 int k_max = std::max(static_cast<int>(n*0.2), 50);
 NumericVector threshold(k_max-30);
 NumericVector effective_sample_size(k_max-30);
 NumericVector shape(k_max-30);
 NumericVector scale(k_max-30);
 NumericVector QQ(k_max-30);
 NumericVector fit(2);
 double Risk =10000.0; 
 int k_best;
 double threshold_best,gamma_best,sigma_best;
 for(int k=30; k<k_max; k++){
 threshold[k-30] = x[k];
 effective_sample_size[k-30] =k;
 if(k==30){
 fit=gpd_simplefit(x,k);
 }else{
  fit=gpd_simplefit(x,k);
 }
 shape[k-30] = fit[0];
 scale[k-30] = fit[3];
 QQ[k-30] = gpd_qq(x,k,shape[k-30],scale[k-30]);
 
 if(QQ[k-30]<Risk){
 k_best=k;
 threshold_best= threshold[k-30];
 gamma_best=shape[k-30];
 sigma_best= scale[k-30];
 Risk = QQ[k-30];
 }
 }

return List::create(
    Named("threshold") = threshold,
    Named("effective_sample_size") = effective_sample_size,
    Named("shape") = shape,
    Named("scale") = scale,
    Named("QQ_discrepancy") = QQ,
    Named("opt_threshold")=threshold_best,
    Named("opt_k") = k_best,
    Named("opt_shape") = gamma_best,
    Named("opt_scale")= sigma_best
  );

}

// [[Rcpp::export]]
NumericMatrix gpd_cluster(ListOf<NumericVector> X, Nullable<NumericVector> K = R_NilValue){

int J=X.size();
NumericMatrix Res(J,7);
NumericVector fit;
for(int j=0; j<J; j++){
 NumericVector x =X[j];
 if (!Rf_isNull(K)){
 NumericVector Kvec = Rcpp::as<NumericVector>(K);
 int k=static_cast<int>(Kvec[j]);
 fit = gpd_simplefit(x,k);
 }else{
 fit = gpd_simplefit(x);
 }
 Res(j,_) = fit;
}
 CharacterVector Name = CharacterVector::create("shape", "shape_CI_lower", "shape_CI_upper","scale","return_level","rl_CI_lower","rl_CI_upper");
 Res.attr("dimnames") = List::create(R_NilValue, Name); 
 return Res;

}

// [[Rcpp::export]]
List gpd_cluster_opt(ListOf<NumericVector> X, int k_min=30, int k_max=500){

 int J=X.size();
 
 int n_min = k_max;
 for(int j = 0; j < J; j++){
   int n = X[j].size();
   if(n < n_min) n_min = n;
  }
  if(k_max >= n_min){
        k_max = n_min;   // ここ重要
  }
  if(k_min >= k_max){
    stop("k_min >= k_max after adjusting for data lengths.");
  }


 NumericMatrix qq_loss(J,k_max-k_min);
 double gamma, sigma;
 NumericVector fit;
 for(int j=0; j<J; j++){
  NumericVector x = X[j];
  for(int k=k_min; k< k_max; k++){
   fit = gpd_simplefit(x,k);
   gamma = fit[0];
   sigma =fit[3];
   double excess, loss=0.0;
   for(int i=0;i<k;i++){
    excess = x[i]-(x[k]-1e-08);
    double p= (i+1.0)/(k+0.2);
    double Q;
    if (std::fabs(gamma) < 1e-08) {
    Q = -sigma * std::log(p);
    }else {
    Q = sigma /((gamma+1)*gamma) * (std::pow(p, -gamma) - 1.0);
    } 
    loss += pow(std::log(excess)-std::log(Q),2);
   }
   loss /=k;
   qq_loss(j,k-k_min)=loss;
  }
 }

 NumericMatrix Loss(k_max-k_min,2); 
 
 for(int k =0; k<(k_max-k_min); k++){
  double qq =0.0;
  for(int j =0; j<J; j++){
   qq += qq_loss(j,k);
  }
  qq /=J;
  Loss(k,0) = k_min+k;
  Loss(k,1) =qq;
 }
 
 double Loss_opt=1000;
 int k_opt = k_min; // stays here only if every loss is NaN
 for(int k=0; k<(k_max-k_min); k++){
  if(Loss(k,1)<Loss_opt){
   k_opt =k+k_min;
   Loss_opt =Loss(k,1);
  }
 }

 NumericMatrix Res(J,8);
 for(int j=0;j<J; j++){
 NumericVector x = X[j];
 Res(j,0) =x[k_opt];
 fit = gpd_simplefit(x,k_opt);
 for(int i=0;i<7;i++){
 Res(j,i+1)=fit[i];
 }
 }

List result;
result["k"] = k_opt;
result["sensitivity"] = Loss;
result["summary"] = Res;


return result;

}


