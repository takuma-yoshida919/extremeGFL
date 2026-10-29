#include <algorithm>
#include <vector>
#include <Rcpp.h>
using namespace Rcpp;




// [[Rcpp::export]]
NumericMatrix homogeneity_edge(NumericVector gamma){

int J = gamma.size();
double L = J*(J-1)/2.0;
NumericMatrix edge(L,3);
int s=0;
for(int i =0; i<J;i++){
 for(int j=i+1;j<J;j++){
 edge(s,0) =i+1;
 edge(s,1) = j+1;
 edge(s,2) = fabs(gamma[i]-gamma[j]);
 s +=1;
 }
}

return edge;

}

// ---------------------------------------------------------------------------
// Lower bound on the shape parameter, and how the support is treated.
//
// For gamma < 0 the GPD has a finite upper endpoint x* = sigma/(-gamma(gamma+1)).
// An observation beyond it has density zero, so the log-likelihood is -Inf.
// Returning a large finite number there instead (the old code clamped
// 1 + gamma(gamma+1)y/sigma at 1e-6) turns an infeasible region into a shallow
// valley that the optimiser can settle in.
//
// The infeasible region is an ISLAND in gamma, not a half line: -gamma(gamma+1)
// is maximised at gamma = -0.5, so the endpoint shrinks to 4*sigma there and
// widens again on both sides. A spurious second optimum therefore sits below the
// island (measured: a cluster with pilot gamma = -0.61 had -loglik 535.8 at
// gamma = -0.60 against 549.7 at -0.40). gamma = -0.5 is also the GPD regularity
// boundary (Smith 1985), where the asymptotics of Section 4 stop applying.
// Bounding gamma at -0.45 removes the island and keeps the estimator in the
// regular region. The Application code already clipped at the same value.
// ---------------------------------------------------------------------------
static const double GFL_GMIN = -0.45;

// log density of the orthogonalised GPD; -Inf outside the support
static inline double logdens_gs(double y, double g, double s){
  if (s <= 0.0) return R_NegInf;
  if (std::fabs(g) < 1e-12) return -std::log(s) - y / s;
  double z = 1.0 + g * (g + 1.0) * y / s;
  if (z <= 0.0) return R_NegInf;
  return std::log(g + 1.0) - std::log(s) - (1.0 / g + 1.0) * std::log(z);
}

// log-likelihood of one cluster at (g, s); -Inf if any observation falls outside
// the support, so that an infeasible scale can never win a comparison
static inline double cluster_loglik(const NumericVector& xj, double g, double s){
  if (!R_finite(s) || s <= 0.0) return R_NegInf;
  double out = 0.0;
  for (int i = 0; i < xj.size(); ++i) {
    double d = logdens_gs(xj[i], g, s);
    if (!R_finite(d)) return R_NegInf;
    out += d;
  }
  return out;
}

// smallest scale keeping every observation of a cluster inside the support
static inline double sigma_floor_one(const NumericVector& xj, double g){
  if (g >= 0.0) return 0.0;
  double k = -g * (g + 1.0);
  if (k <= 0.0) return 0.0;
  double mx = 0.0;
  for (int i = 0; i < xj.size(); ++i) if (xj[i] > mx) mx = xj[i];
  return k * mx;
}

// Gradient of the NEGATIVE log-likelihood with respect to the shape parameters.
//
// The analytic expression contains (1/gamma^2)*log(z) and -(1/gamma)*t, which
// cancel to O(1) as gamma -> 0; evaluating them separately loses all precision
// near zero, which is why the original code guarded |gamma| < 1e-3. But that
// guard returned ZERO, which is not the limit -- the limit is 1 - 2t + t^2/2 with
// t = y/sigma. Returning zero freezes every cluster whose shape sits near zero
// (Section 5 has 100 of them by construction), so those coordinates never move,
// D*gamma = u can never be met on their edges, and the ADMM runs to iter_max.
// Central differences of the log density are stable there and agree with the
// analytic formula to ~1e-9, so the small-gamma branch now uses them.
// [[Rcpp::export]]
NumericVector gpd_grad_gamma(NumericVector g,
             ListOf<NumericVector> X,
             NumericVector sigma_ini) {


  int J = g.size();
  NumericVector gr_value(J);

  for (int j = 0; j < J; ++j) {
    NumericVector xj = X[j];
    int nj = xj.size();
    double gj = g[j];
    double sigmaj = sigma_ini[j];
    double sum_gr = 0.0;
    double val_0;
    if(fabs(gj) < 1e-03) {
      const double d = 1e-5;
      for (int i = 0; i < nj; ++i) {
        double p = logdens_gs(xj[i], gj + d, sigmaj), m = logdens_gs(xj[i], gj - d, sigmaj);
        if(!R_finite(p) || !R_finite(m)){ sum_gr = R_NaN; break; }   // outside the support
        sum_gr += (p - m) / (2.0 * d);
      }
      gr_value[j] = -sum_gr;
      }else{
    for (int i = 0; i < nj; ++i) {
      val_0 = 1.0 + gj * (gj+1.0) * xj[i] / sigmaj;
      if(val_0 <= 0.0){ sum_gr = R_NaN; break; }                     // outside the support
      double val_1 = 1.0/(gj+1.0);
      double val_2 = (1.0/pow(gj,2))*log(val_0);
      double val_3 = -(1.0/gj+1.0)*(1.0/val_0)*(2.0*gj+1.0)*xj[i]/sigmaj;

      sum_gr += val_1+val_2+val_3;
    }
    gr_value[j] =  -sum_gr;
  }
 }
  return gr_value;
}


// "a" is SCAD's second parameter. Fan & Li (2001) recommend 3.7 from a Bayes
// risk argument for the normal-mean problem in ordinary regression; there is no
// reason that transfers to fusing GPD shape parameters. Here it has a direct
// reading: the screening separates boundary edges from interior ones only where
//     d_within <= lambda < d_bdry / a,
// which is non-empty iff d_bdry / d_within > a. Measured on the 2026-09-08
// Section 5 design that ratio is about 6.5, so a = 3.7 leaves a narrow window
// and a smaller a widens it. SCAD needs a > 2 to stay continuous.
// [[Rcpp::export]]
NumericVector scad_weight(NumericVector weight, NumericMatrix edge, double lambda,
                          double a = 3.7){

  int L = edge.nrow();
  NumericVector scad(L);
  
  for(int i = 0; i < L; i++){
    int idx = edge(i, 0)-1; // R の列は 0 始まり
    int idy = edge(i, 1)-1;
    double cond1 = fabs(weight[idx] - weight[idy]);
    
    if(cond1 <= lambda){
      scad[i] = 1.0;
    } else if(cond1 > lambda && cond1 <= a * lambda){
      scad[i] = (a * lambda - cond1) / ((a - 1) * lambda);
    } else {
      scad[i] = 0.0;
    }
  }
  return scad;
}


// [[Rcpp::export]]
NumericVector grad_pen(NumericVector gamma,
                                  NumericMatrix edge,
                                  NumericVector U, NumericVector S,
                                  double rho) {

    int L = edge.nrow();
    int J = gamma.size();

    Rcpp::NumericVector pen(J, 0.0);

    for (int i = 0; i < L; i++) {

        int idx = edge(i,0) - 1;
        int idy = edge(i,1) - 1;

        double vi = S[i] - rho * U[i];
        double diff = gamma[idx] - gamma[idy];

        // 線形項
        // d/d(gamma_idx) of  S*(diff - U) + rho/2*(diff - U)^2  with diff = gamma_idx - gamma_idy
        //   = (S - rho*U) + rho*diff = vi + rho*diff
        pen[idx] += vi;
        pen[idy] -= vi;

        // 二乗項
        pen[idx] += rho * diff;
        pen[idy] -= rho * diff;
    }

    return pen;
}

// [[Rcpp::export]]
List soft_threshold(NumericVector gamma, NumericVector U, NumericVector S, NumericMatrix edge, NumericVector scad, double lambda, double rho){
 int J=gamma.size();
 int L = edge.nrow();
 NumericVector U_new(L), S_new(L);
 NumericVector s_vec(J,0.0);
 double r_norm=0.0, s_norm=0.0;
 NumericVector Ay(J,0.0);
 double Ax=0.0, c=0.0,Ay_norm=0.0;

 for(int i=0; i<L; i++){
   int idx = edge(i, 0)-1;
   int idy = edge(i, 1)-1;
   U_new[i] =gamma[idx]-gamma[idy]+S[i]/rho;
   double soft = std::max(fabs(U_new[i])-lambda*scad[i]/rho,0.0);
   if(soft==0){
   U_new[i]=0.0;
   }else{
   U_new[i]=(U_new[i]/fabs(U_new[i]))*soft;
   } 
  S_new[i] = S[i] +rho*(gamma[idx]-gamma[idy]-U_new[i]);
  r_norm += (gamma[idx]-gamma[idy]-U_new[i])*(gamma[idx]-gamma[idy]-U_new[i]);
  s_vec[idx] -= rho*(U_new[i]-U[i]);
  s_vec[idy] += rho*(U_new[i]-U[i]);
  
  Ax +=  (gamma[idx]-gamma[idy])*(gamma[idx]-gamma[idy]);
  c += U_new[i]*U_new[i];
  Ay[idx] -= S_new[i];
  Ay[idy] += S_new[i]; 
 }
 Ax = std::pow(Ax,0.5);
 c=std::pow(c,0.5);
 for(int j=0; j<J; j++){
    s_norm += s_vec[j] * s_vec[j];
    Ay_norm += Ay[j]*Ay[j]; 
 }
 r_norm = pow(r_norm,0.5);
 s_norm = pow(s_norm,0.5);
 Ay_norm =pow(Ay_norm,0.5);

 double ep =1e-03;
 double e_pri = pow(L,0.5)*ep+ep*std::max(Ax,c);
 double e_dual = pow(J,0.5)*ep + ep*Ay_norm;
 
 
 List result;
 result["U"] = U_new;
 result["S"] = S_new;
 result["primal"] =r_norm;
 result["dual"] =s_norm;
 result["ep_primal"] = e_pri;
 result["ep_dual"] = e_dual;
  
 return result;

}

// ---------------------------------------------------------------------------
// Helpers for the gamma-step of ADMM_GPD_GFL.
//
// Equation (3.14) of the paper asks for
//     (gamma, sigma) = argmin  l(gamma, sigma) + s'(D gamma - u) + rho/2 ||D gamma - u||^2 ,
// a JOINT minimisation. It is solved here by block coordinate descent:
// a Fisher-scoring step in gamma followed by an exact per-cluster step in sigma.
// The (gamma, sigma_w) parameterisation of Section 2 is orthogonal
// (E[d^2 log h / dgamma dsigma] = 0), so the two blocks are asymptotically
// uncoupled and one sweep is first-order accurate for the joint solution.
//
// The gamma-subproblem has Hessian  diag(l''_j) + rho * D'D. Replacing l''_j by
// the expected information n_j/(gamma_j+1)^2 (always positive) and noting that
// D'D is the graph Laplacian makes the system sparse and SPD, so it is solved
// by diagonally preconditioned conjugate gradient at O(J + L) per CG iteration.
// ---------------------------------------------------------------------------

// Negative log-likelihood, smooth in gamma. Used only inside the optimiser;
// gpd_logL further below keeps its own |gamma| < 0.005 switch and is what the
// BIC/AIC are computed from.
static double nll_smooth(ListOf<NumericVector> X, const NumericVector& g, const NumericVector& s){
  int J = g.size(); double val = 0.0;
  for(int j = 0; j < J; ++j){
    NumericVector xj = X[j]; int nj = xj.size();
    double gj = g[j], sj = s[j], sum_log = 0.0;
    for(int i = 0; i < nj; ++i){
      double d = logdens_gs(xj[i], gj, sj);
      if(!R_finite(d)) return R_PosInf;              // observation outside the support
      sum_log += d;
    }
    val -= sum_log;
  }
  return val;
}

// value of the augmented Lagrangian at (gamma, sigma)
static double aug_value(ListOf<NumericVector> X, const NumericVector& g, const NumericVector& s,
                        const NumericMatrix& edge, const NumericVector& U,
                        const NumericVector& S, double rho){
  int J = g.size(), L = edge.nrow();
  for(int j = 0; j < J; ++j)
    if(g[j] < GFL_GMIN || g[j] > 2.0 || s[j] <= 0.0) return R_PosInf;
  double val = nll_smooth(X, g, s);
  for(int m = 0; m < L; m++){
    double d = g[edge(m,0)-1] - g[edge(m,1)-1] - U[m];
    val += S[m]*d + rho/2.0*d*d;
  }
  return val;
}

// sigma-step: sigma carries no penalty, so given gamma the likelihood separates
// across clusters and each sigma_j solves a 1-d problem exactly.
//
// The per-cluster solver is factored out because the post-fusion refit further
// below needs the same 1-d problem one cluster at a time. Returning s_in when the
// Newton iteration fails reproduces the previous "leave sg[j] alone" behaviour.
//
// The iteration is an ASCENT and not a bare Newton on the score (2026-09-17).
// The score of the scale is nearly flat far out in the tail, so on a heavy-tailed
// sample a single Newton step can land orders of magnitude above the maximum and
// the iteration then stays there: the step from that point is small, the
// feasibility guard is satisfied, and a value with no likelihood meaning is
// returned as the MLE. It surfaced in the Monte = 1000 run of Section 5, where
// four group refits out of 1.1 million cluster-replicates came back with sigma
// near 1e7 and gamma at the edge of its search region, at a likelihood BELOW the
// one they started from -- for the worst of them, -1847 against -614 at the same
// shape (_scratch/refit/monte1000/check_is_it_a_maximum.R). Carrying the
// likelihood along and backtracking on any step that lowers it makes the
// iteration monotone, which is the property the post-fusion refit below already
// assumes it has. Where the Newton was converging this changes nothing: there
// every full step raises the likelihood and is taken at t = 1 as before.
static double sigma_mle_one(const NumericVector& xj, double gj, double s_in, int n_newton){
  int nj = xj.size();
  if(nj == 0) return s_in;
  double s = s_in;
  // sigma has to stay above the support floor, otherwise some observation
  // falls outside the fitted distribution and the likelihood is -Inf
  double floor_j = sigma_floor_one(xj, gj)*(1.0 + 1e-10) + 1e-12;
  if(s <= floor_j) s = floor_j*(1.0 + 1e-6) + 1e-9;

  double ll = cluster_loglik(xj, gj, s);
  if(!R_finite(ll)){
    // The incoming value is unusable -- the cluster-wise pilot can return a
    // negative scale on such a sample. Start from a moment-type value instead of
    // giving up, so that the caller is not handed an infeasible profile.
    double mean_x = 0.0;
    for(int i = 0; i < nj; ++i) mean_x += xj[i];
    mean_x /= (double)nj;
    double s0 = (gj + 1.0)*mean_x;
    if(!(s0 > floor_j)) s0 = floor_j*(1.0 + 1e-6) + 1e-9;
    ll = cluster_loglik(xj, gj, s0);
    if(!R_finite(ll)) return s_in;
    s = s0;
  }

  for(int it = 0; it < n_newton; it++){
    double d1 = 0.0, d2 = 0.0;
    if(std::fabs(gj) < 1e-10){
      for(int i = 0; i < nj; ++i){ d1 += 1.0/s - xj[i]/(s*s);
                                   d2 += -1.0/(s*s) + 2.0*xj[i]/(s*s*s); }
    } else {
      double k = gj*(gj+1.0), w = 1.0/gj + 1.0;
      for(int i = 0; i < nj; ++i){
        double c = k*xj[i], den = s*(s+c);
        d1 += 1.0/s - w*c/den;
        d2 += -1.0/(s*s) + w*c*(2.0*s + c)/(den*den);
      }
    }
    if(std::fabs(d2) < 1e-12) break;

    // d1 and d2 are derivatives of the NEGATIVE log-likelihood, so s - d1/d2 is
    // the Newton step towards its minimum. Halve it until the step is feasible
    // AND does not lower the likelihood.
    //
    // The comparison carries a tolerance rather than being exact. Close to the
    // optimum a Newton step changes the likelihood by an amount at the level of
    // round-off, and an exact test then rejects the last step for no reason: it
    // was measured to move the estimate in the last digits on ordinary
    // replicates, and through the criterion to a different partition on one of
    // five. The tolerance is far below anything the guard is there to catch --
    // the failures it exists for lose hundreds of log-likelihood units.
    const double slack = 1e-10*(1.0 + std::fabs(ll));
    double step = d1/d2;
    bool moved = false, done = false;
    for(int b = 0; b < 60; ++b){
      double s_new = s - step;
      if(s_new > floor_j && R_finite(s_new)){
        double ll_new = cluster_loglik(xj, gj, s_new);
        if(R_finite(ll_new) && ll_new >= ll - slack){
          done = std::fabs(s_new - s) < 1e-10*std::max(1.0, s);
          s = s_new; ll = ll_new; moved = true;
          break;
        }
      }
      step *= 0.5;
    }
    if(!moved || done) break;   // no uphill step of this form: already at the optimum
  }
  return (s > floor_j && R_finite(s)) ? s : s_in;
}

static void sigma_step(ListOf<NumericVector> X, const NumericVector& g, NumericVector& sg,
                       int n_newton){
  int J = g.size();
  for(int j = 0; j < J; j++){
    NumericVector xj = X[j];
    if(xj.size() == 0) continue;
    sg[j] = sigma_mle_one(xj, g[j], sg[j], n_newton);
  }
}

// Exact MLE of every scale parameter given the shape parameters. Exposed so
// that extremeGFL.R can refit all sigma_j once the group-wise shape has been
// assigned; sigma is unpenalised, so this is J independent 1-d problems.
// [[Rcpp::export]]
NumericVector gpd_sigma_mle(ListOf<NumericVector> X, NumericVector gamma,
                            NumericVector sigma_start, int n_newton = 30){
  NumericVector s = clone(sigma_start);
  sigma_step(X, gamma, s, n_newton);
  return s;
}

// ---------------------------------------------------------------------------
// Post-fusion refit: the MLE of the low-dimensional model the selected partition
// defines.
//
// The ADMM returns a PENALISED estimate, and extremeGFL.R turned it into a
// group-wise common shape by taking max(gamma_est[A]). At an exactly converged
// ADMM every gamma inside a fused group is equal, so that maximum is the
// identity. The primal residual does not reach tolerance in practice, though, so
// the values differ, and the maximum of m noisy estimates is biased upwards by an
// amount that grows with the group size and with the residual. Loosening the
// stopping rule makes that worse rather than better.
//
// Refitting removes the dependence on how far the ADMM ran. Given the partition,
// each group solves
//     max over (gamma, sigma_1..sigma_m)  sum_{k in A} sum_i log h(x_ki | gamma, sigma_k)
// which is exactly the model whose sandwich variance gpd_neff_group computes, so
// the point estimate and the reported variance finally refer to the same
// estimator. A singleton group reduces to the ordinary cluster-wise MLE, i.e. the
// estimator is the relaxed / post-selection one: the penalty selects the
// partition and no longer shrinks the estimate.
//
// The (gamma, sigma_w) parameterisation of Section 2 is orthogonal, so the blocks
// are alternated rather than solved jointly: sigma_k exactly by the 1-d Newton
// above, gamma by Fisher scoring with the expected information n_A/(gamma+1)^2 --
// the same quantity the ADMM gamma-step uses as W, always positive and needing no
// numerical differentiation. Backtracking on the profile keeps the sweep monotone.
// ---------------------------------------------------------------------------

// d(-loglik)/dgamma of one cluster at (g, s); NaN if an observation lies outside
// the support. Mirrors gpd_grad_gamma, including its central-difference branch
// for |gamma| < 1e-3, where the analytic terms cancel to O(1).
static double dnll_dgamma_one(const NumericVector& xj, double g, double s){
  int nj = xj.size();
  double sum_gr = 0.0;
  if(std::fabs(g) < 1e-03){
    const double d = 1e-5;
    for(int i = 0; i < nj; ++i){
      double p = logdens_gs(xj[i], g + d, s), m = logdens_gs(xj[i], g - d, s);
      if(!R_finite(p) || !R_finite(m)) return R_NaN;
      sum_gr += (p - m) / (2.0 * d);
    }
  } else {
    for(int i = 0; i < nj; ++i){
      double val_0 = 1.0 + g * (g + 1.0) * xj[i] / s;
      if(val_0 <= 0.0) return R_NaN;
      sum_gr += 1.0/(g + 1.0) + (1.0/(g*g))*std::log(val_0)
                - (1.0/g + 1.0)*(1.0/val_0)*(2.0*g + 1.0)*xj[i]/s;
    }
  }
  return -sum_gr;
}

// Profile at a given gamma: solve every sigma of the group exactly, then return
// the negative log-likelihood. s is updated in place and warm starts the next call.
static double group_profile_nll(ListOf<NumericVector> X, const IntegerVector& A,
                                double g, std::vector<double>& s, int n_newton){
  int m = A.size();
  double nll = 0.0;
  for(int k = 0; k < m; ++k){
    NumericVector xk = X[A[k]-1];
    int nk = xk.size();
    if(nk == 0) continue;
    double floor_k = sigma_floor_one(xk, g)*(1.0 + 1e-10) + 1e-12;
    s[k] = sigma_mle_one(xk, g, s[k], n_newton);
    // sigma_mle_one leaves the start value in place when its Newton fails; the
    // profile must stay feasible, so put it back above the floor if that happened
    if(!R_finite(s[k]) || !(s[k] > floor_k)) s[k] = floor_k*(1.0 + 1e-6) + 1e-9;
    double sum_log = 0.0;
    for(int i = 0; i < nk; ++i){
      double d = logdens_gs(xk[i], g, s[k]);
      if(!R_finite(d)) return R_PosInf;
      sum_log += d;
    }
    nll -= sum_log;
  }
  return nll;
}

// "groups" is the list igraph::groups(components(g)) returns: one integer vector
// of 1-based cluster indices per group, covering every cluster exactly once.
// [[Rcpp::export]]
List gpd_refit_groups(ListOf<NumericVector> X, List groups,
                      NumericVector gamma_start, NumericVector sigma_start,
                      int max_sweep = 50, double tol = 1e-10, int n_newton = 30){
  int G = groups.size();
  NumericVector gamma_out = clone(gamma_start);
  NumericVector sigma_out = clone(sigma_start);
  IntegerVector sweeps(G);
  LogicalVector converged(G);

  for(int r = 0; r < G; ++r){
    IntegerVector A = as<IntegerVector>(groups[r]);
    int m = A.size();
    if(m == 0){ converged[r] = TRUE; continue; }

    // Start from the group mean of the incoming shapes. At a converged ADMM the
    // values are identical, so this is the common value itself; it is only a
    // starting point for the maximisation in any case.
    double g = 0.0, nA = 0.0;
    std::vector<double> s(m);
    for(int k = 0; k < m; ++k){
      NumericVector xk = X[A[k]-1];
      g += gamma_start[A[k]-1];
      s[k] = sigma_start[A[k]-1];
      nA += (double)xk.size();
    }
    g /= (double)m;
    if(g < GFL_GMIN) g = GFL_GMIN;
    if(g > 2.0)      g = 2.0;

    double nll = group_profile_nll(X, A, g, s, n_newton);
    if(nA <= 0.0 || !R_finite(nll)){
      // nothing to fit, or the group is infeasible: keep a common shape so that
      // the partition is still reflected, and leave the scales alone
      for(int k = 0; k < m; ++k) gamma_out[A[k]-1] = g;
      sweeps[r] = 0;
      continue;
    }

    int it = 0;
    for(; it < max_sweep; ++it){
      double d1 = 0.0; bool bad = false;
      for(int k = 0; k < m; ++k){
        NumericVector xk = X[A[k]-1];
        if(xk.size() == 0) continue;
        double dk = dnll_dgamma_one(xk, g, s[k]);
        if(!R_finite(dk)){ bad = true; break; }
        d1 += dk;
      }
      if(bad) break;

      double info = nA/((g + 1.0)*(g + 1.0));     // expected information, always > 0
      if(!(info > 0) || !R_finite(info)) break;
      double step = d1/info;
      if(!R_finite(step)) break;

      // backtracking on the profile, staying inside [GFL_GMIN, 2]
      double t = 1.0, g_new = g, nll_new = nll;
      bool ok = false;
      std::vector<double> s_try(m);
      for(int b = 0; b < 40; ++b){
        g_new = g - t*step;
        if(g_new < GFL_GMIN) g_new = GFL_GMIN;
        if(g_new > 2.0)      g_new = 2.0;
        s_try = s;
        nll_new = group_profile_nll(X, A, g_new, s_try, n_newton);
        if(R_finite(nll_new) && nll_new <= nll){ ok = true; break; }
        t *= 0.5;
      }
      if(!ok){ converged[r] = TRUE; break; }      // already at the profile optimum
      double moved = std::fabs(g_new - g);
      g = g_new; s = s_try; nll = nll_new;
      if(moved < tol*std::max(1.0, std::fabs(g))){ converged[r] = TRUE; break; }
    }
    sweeps[r] = it + 1;

    for(int k = 0; k < m; ++k){ gamma_out[A[k]-1] = g; sigma_out[A[k]-1] = s[k]; }
  }

  return List::create(_["shape"] = gamma_out, _["scale"] = sigma_out,
                      _["sweeps"] = sweeps, _["converged"] = converged);
}

// y <- (W + rho * D'D) x , with D'D the graph Laplacian of "edge"
static void hess_mult(const NumericVector& x, const NumericVector& W,
                      const NumericMatrix& edge, double rho, NumericVector& y){
  int J = x.size(), L = edge.nrow();
  for(int j = 0; j < J; j++) y[j] = W[j]*x[j];
  for(int m = 0; m < L; m++){
    int a = edge(m,0)-1, b = edge(m,1)-1;
    double d = rho*(x[a] - x[b]);
    y[a] += d; y[b] -= d;
  }
}

// diagonally preconditioned CG for (W + rho D'D) d = -grad
static NumericVector cg_solve(const NumericVector& grad, const NumericVector& W,
                              const NumericMatrix& edge, double rho,
                              int cg_max, double cg_tol){
  int J = grad.size(), L = edge.nrow();
  NumericVector dg(J), d(J), r(J), z(J), p(J), Ap(J);
  for(int j = 0; j < J; j++) dg[j] = W[j];
  for(int m = 0; m < L; m++){ dg[edge(m,0)-1] += rho; dg[edge(m,1)-1] += rho; }
  double rz = 0.0, r0 = 0.0;
  for(int j = 0; j < J; j++){ d[j] = 0.0; r[j] = -grad[j]; z[j] = r[j]/dg[j]; p[j] = z[j];
                              rz += r[j]*z[j]; r0 += r[j]*r[j]; }
  if(r0 == 0.0) return d;
  for(int it = 0; it < cg_max; it++){
    hess_mult(p, W, edge, rho, Ap);
    double pAp = 0.0;
    for(int j = 0; j < J; j++) pAp += p[j]*Ap[j];
    if(pAp <= 0) break;
    double alpha = rz/pAp, rr = 0.0;
    for(int j = 0; j < J; j++){ d[j] += alpha*p[j]; r[j] -= alpha*Ap[j]; rr += r[j]*r[j]; }
    if(rr <= cg_tol*cg_tol*r0) break;
    double rz_new = 0.0;
    for(int j = 0; j < J; j++){ z[j] = r[j]/dg[j]; rz_new += r[j]*z[j]; }
    double beta = rz_new/rz; rz = rz_new;
    for(int j = 0; j < J; j++) p[j] = z[j] + beta*p[j];
  }
  return d;
}


// Solver settings, chosen by measurement (see below); keep the comments OUT of the
// argument list, the Rcpp attribute parser does not tolerate them there.
//   inner_max = 1  "inexact ADMM": one Fisher-scoring step per outer iteration. The
//                  outer loop re-solves the subproblem anyway, so the outer iteration
//                  count is unchanged while each iteration costs a third as much.
//   eps = 1e-6     Do NOT loosen this. At 1e-5 the algorithm stops early and the
//                  grouping itself changes; an early stop always looks MORE fused
//                  than the truth, because the dual has not yet grown enough to
//                  push u away from zero.
//   cg_max = 40    The CG solve is not the bottleneck; halving it changes nothing.
//
// EDGES WITH SCAD WEIGHT ZERO ARE DROPPED. rho_{lambda,a}(d) = 0 once
// d > a*lambda, so those edges carry no penalty at all; leaving them in the
// splitting only pollutes D'D and the residual norms. On this graph they are the
// large majority at small lambda (3636 of 4384 at lambda = 0.0055).
//
// splitting: three algebraically identical ways to place the weights, which
// behave very differently numerically. Writing the constraint as
// q_m (gamma_j - gamma_k) = u_m with step size rho_m, the u-update threshold is
// lambda*n*w_m/(q_m*rho_m) and the Hessian picks up q_m^2*rho_m per edge.
//   0 "threshold"  q_m = 1, rho_m = rho          -- weights live in the threshold,
//                  which then spans the range of w (four orders here) while a
//                  single rho has to serve all edges.
//   1 "metric"     q_m = 1, rho_m = rho*w_m      -- diagonal metric: uniform
//                  threshold, Laplacian scaled by w (Giselsson & Boyd 2017).
//   2 "absorb"     q_m = w_m, rho_m = rho        -- weights folded into D: uniform
//                  threshold, Laplacian scaled by w^2.
// Which converges fastest is not settled by theory, so it is an argument.
// ---------------------------------------------------------------------------
// The grouping the caller would read off if the ADMM stopped at this iteration:
// connected components of the graph on the ACTIVE edges whose split variable is
// exactly zero. Inactive edges are unpenalised and their u is generically
// nonzero, which matches the U_full expansion at the end of the solver.
//
// fp is a fingerprint of the PARTITION only, not of the union order: components
// are labelled by their smallest vertex, so two iterations with the same
// partition always give the same fp. That is what lets the stopping rule be
// judged on when the grouping stops moving instead of on the residual. Its
// largest value is about J^3/2 = 6.7e8 at J = 1100, exactly representable.
// ---------------------------------------------------------------------------
static void partition_now(int J, int A, const std::vector<int>& ea, const std::vector<int>& eb,
                          const std::vector<double>& u, std::vector<int>& par,
                          std::vector<int>& canon, int& K, int& n_zero, double& fp){
  for(int j = 0; j < J; ++j){ par[j] = j; canon[j] = -1; }
  n_zero = 0;
  for(int k = 0; k < A; ++k){
    if(u[k] != 0.0) continue;
    ++n_zero;
    int a = ea[k], b = eb[k];
    while(par[a] != a){ par[a] = par[par[a]]; a = par[a]; }
    while(par[b] != b){ par[b] = par[par[b]]; b = par[b]; }
    if(a != b) par[a] = b;
  }
  K = 0; fp = 0.0;
  for(int j = 0; j < J; ++j){
    int a = j;
    while(par[a] != a){ par[a] = par[par[a]]; a = par[a]; }
    par[j] = a;   // full compression: callers rely on par[j] being the root
    if(canon[a] < 0){ canon[a] = j; ++K; }
    fp += (double)(j + 1) * (double)(canon[a] + 1);
  }
}

// [[Rcpp::export]]
List ADMM_GPD_GFL(ListOf<NumericVector> X, NumericVector gamma_ini, NumericVector sigma_ini,
                  NumericMatrix edge, NumericVector weight, double lambda,
                  int sigma_update = 1, int iter_max = 500, int inner_max = 1,
                  double rho0 = 1.0, double eps = 1e-6,
                  int cg_max = 40, double cg_tol = 1e-4,
                  Nullable<NumericVector> U_init = R_NilValue,
                  Nullable<NumericVector> S_init = R_NilValue,
                  double n_scale = -1.0, double scad_a = 3.7, int splitting = 0,
                  double rho_mu = 2.0, double rho_tau = 2.0, int trace = 0,
                  double eps_p = -1.0, double eps_d = -1.0,
                  int stop_rule = 1, int stop_minit = 100, int stop_W = 50,
                  int stop_delta = 2, double stop_delta_rel = 0.01,
                  int stop_W_long = 500, int stop_minit_long = 300,
                  double stop_eps_pri = 1e-3, double lambda_prev = -1.0,
                  double relax = 1.0, double rho_min = 0.0,
                  int dual_seed = 0, double seed_tau = -1.0){

 NumericVector gamma = clone(gamma_ini);
 NumericVector sigma = clone(sigma_ini);
 int J = gamma.size();
 int L = edge.nrow();

 NumericVector nj_v(J);
 for(int j = 0; j < J; j++) nj_v[j] = ((NumericVector)X[j]).size();

 // ---------------------------------------------------------------------------
 // Scale of lambda.
 //
 // The log-likelihood is the plain sum of (3.13), so its curvature in a single
 // gamma_j is n_j/(gamma_j+1)^2 ~ 71 for n_j = 120, while the SCAD weight compares
 // |gamma~_j - gamma~_k|, a quantity of order 0.06. Feeding the same lambda to both
 // puts them orders of magnitude apart and the screening is dead wherever fusion
 // happens. lambda therefore lives on the PER-OBSERVATION scale and the penalty
 // carries the factor n:
 //
 //     l(gamma, sigma) + n*lambda*sum_e rho_{lambda,a}(d_e)|gamma_j - gamma_k|
 //
 // which is (3.13) with a per-cluster normalised likelihood, multiplied by n.
 // a*lambda is then directly comparable with the pilot differences, and
 // lambda = max_e d_e is where every weight reaches 1.
 // ---------------------------------------------------------------------------
 if(n_scale <= 0){
   double sacc = 0.0; for(int j = 0; j < J; j++) sacc += nj_v[j];
   n_scale = (J > 0) ? sacc/J : 1.0;
 }
 const double pen_lambda = n_scale * lambda;
 NumericVector scad = scad_weight(weight, edge, lambda, scad_a);

 // ---- active edge set: those that actually carry a penalty --------------------
 std::vector<int> act;
 act.reserve(L);
 for(int m = 0; m < L; m++) if(scad[m] > 0.0) act.push_back(m);
 const int A = (int)act.size();

 std::vector<int> ea(A), eb(A);
 std::vector<double> w(A), q(A), rs(A), u(A, 0.0), s(A, 0.0), cq(A);
 for(int k = 0; k < A; k++){
   int m = act[k];
   ea[k] = (int)edge(m,0) - 1; eb[k] = (int)edge(m,1) - 1; w[k] = scad[m];
   q[k]  = (splitting == 2) ? w[k] : 1.0;
   rs[k] = (splitting == 1) ? w[k] : 1.0;
 }

 // warm start, carried on the UNSCALED constraint so it is comparable across
 // splittings and across lambda (the active set changes with lambda)
 if(U_init.isNotNull()){
   NumericVector u0(U_init);
   if(u0.size() == L) for(int k = 0; k < A; k++) u[k] = q[k]*u0[act[k]];
 }
 // The dual carried over from the previous lambda has to be RESCALED. At the
 // optimum a non-fused edge sits exactly on its bound, |s_k| = pen_lambda*w_k/q_k,
 // which is proportional to lambda*w_k(lambda). Carrying s across unchanged while
 // the soft threshold thr = pen_lambda*w_k/(q_k*rho) grows with lambda leaves the
 // dual too small for the new threshold, so |v| = |d + s/rho| falls under it on
 // nearly every edge and the solve OVER-FUSES at once. The iterations that follow
 // are then spent re-accumulating the dual, edge by edge, to undo it -- which is
 // the monotone climb in K seen at large lambda.
 //
 // n_scale is the same at both lambda, so it cancels; the SCAD weight does not,
 // since it is itself a function of lambda. An edge that was inactive before has
 // s0 = 0 and needs no scaling.
 if(S_init.isNotNull()){
   NumericVector s0(S_init);
   if(s0.size() == L){
     if(lambda_prev > 0.0){
       NumericVector scad_prev = scad_weight(weight, edge, lambda_prev, scad_a);
       for(int k = 0; k < A; k++){
         const int m = act[k];
         const double den = lambda_prev * scad_prev[m];
         const double num = lambda * w[k];
         const double fac = (den > 0.0 && R_finite(den)) ? num/den : 1.0;
         s[k] = fac * s0[m] / q[k];
       }
     } else {
       for(int k = 0; k < A; k++) s[k] = s0[act[k]]/q[k];
     }
   }
 }

 // ---- dual seeding from the pilot -------------------------------------------
 // A fused edge cannot separate until its dual has grown to pen_lambda*w_k/q_k,
 // at a rate alpha*rho*d per iteration. At large lambda that bound is ~54 while d
 // is of order 0.01, so the cascade takes hundreds of iterations and the solve
 // spends them undoing an over-fusion it created in its first five iterations.
 //
 // Seeding puts the dual where the pilot says it belongs. The first u-step cuts
 // edge k when |rho*d + s_k| > pen_lambda*w_k/q_k; choosing
 //     s_k = sign(dhat_k) * max(0, pen_lambda*w_k/q_k - rho*tau)
 // makes that condition reduce to |d| > tau exactly. tau defaults to lambda,
 // which is on the scale of the pilot differences by construction of the penalty.
 //
 // The clamp at zero keeps |s_k| <= pen_lambda*w_k/q_k, i.e. inside the dual
 // feasible set. An earlier min-norm seeding attempt ignored that bound and made
 // gamma diverge; this cannot, because the seed never exceeds the bound.
 if(dual_seed == 2 || (dual_seed == 1 && S_init.isNull())){
   const double tau = (seed_tau > 0.0) ? seed_tau : lambda;
   for(int k = 0; k < A; k++){
     const double dhat = weight[ea[k]] - weight[eb[k]];
     const double cap  = pen_lambda*w[k]/q[k];
     double sk = cap - rho0*rs[k]*tau;
     if(sk < 0.0) sk = 0.0;
     s[k] = (dhat >= 0.0) ? sk : -sk;
   }
 }

 // Make the starting point feasible: lift any pilot shape up to the bound, then
 // put every scale above its support floor. About 0.2% of cluster-wise fits land
 // below -0.45, and one infeasible cluster makes the objective +Inf at once.
 for(int j = 0; j < J; j++) if(gamma[j] < GFL_GMIN) gamma[j] = GFL_GMIN;
 sigma_step(X, gamma, sigma, 20);

 NumericVector cand(J), W(J), gr(J), dstep(J), Ap(J), pv(J), rv(J), zv(J), dg(J);
 double rho = rho0, r_norm = 0.0, s_norm = 0.0;
 // diagnostics for the penalty-parameter update
 int rho_up = 0, rho_down = 0;
 double rho_lo = rho0, rho_hi = rho0;
 // Per-iteration record: iter, rho, r_norm, s_norm, ep_primal, ep_dual, K,
 // n_zero_edges, partition fingerprint. eps enters ONLY the stopping test and
 // never the updates, so the trajectory does not depend on it: any candidate
 // pair of tolerances can be evaluated from this trace exactly, without rerunning.
 NumericMatrix rho_trace(trace ? iter_max : 0, 11);
 // trace >= 2: the group-mean shape per cluster, one column per iteration.
 // This is the estimate the partition implies, which is what the reported
 // estimator actually depends on: the raw gamma keeps moving inside a settled
 // group, and two clusters with nearly equal gamma swapping groups changes it
 // by almost nothing. J x iter_max doubles, about 4 MB at J = 1100.
 NumericMatrix gbar_trace((trace >= 2) ? J : 0, (trace >= 2) ? iter_max : 0);
 std::vector<int> uf_par(J), uf_canon(J);
 int tr_K = 0, tr_nz = 0; double tr_fp = 0.0;
 // Split of the primal residual: the part coming from edges the soft threshold
 // set to zero, and the rest. r_fused is the shape difference that survives on
 // an edge the u-step declared fused, so it measures exactly the discontinuity
 // between the thresholding and the gamma-step.
 double r_fused = 0.0, r_free = 0.0;
 // Second exit: the grouping has stopped moving. Boyd's primal test is never met
 // on this problem (measured: the primal residual never comes within a factor of
 // 2.5 of its own tolerance at any iteration), but the partition does settle, and
 // the partition is all the caller uses -- the estimate is refit by
 // gpd_refit_groups afterwards. So: primal at a relaxed tolerance, dual at the
 // tight one (it reaches machine zero anyway, and requiring it is what rules out
 // the spurious early plateaus), plus K flat across a window.
 const int SW   = (stop_W > 0) ? stop_W : 1;
 const int SWL  = (stop_W_long > 0) ? stop_W_long : 1;
 const int SBUF = (SW > SWL) ? SW : SWL;
 std::vector<int> Khist(SBUF, 0);
 int Kh_n = 0, stopped_by = 0; bool k_stable = false;
 // spread of K over the last w recorded iterations
 auto kspread = [&](int w) -> int {
   int idx0 = (Kh_n - 1) % SBUF; if(idx0 < 0) idx0 += SBUF;
   int lo = Khist[idx0], hi = lo;
   for(int b = 1; b < w; ++b){
     int idx = (Kh_n - 1 - b) % SBUF; if(idx < 0) idx += SBUF;
     const int v = Khist[idx];
     if(v < lo) lo = v;
     if(v > hi) hi = v;
   }
   return hi - lo;
 };
 // the two Boyd tolerances at the final iterate. Both are LINEAR in eps, so
 // eps * r_norm/ep_primal is exactly the eps that would have passed the primal
 // test at that iterate -- which is what a claim about loosening it needs.
 double ep_primal = 0.0, ep_dual = 0.0;
 int iter_used = iter_max; bool converged = false;

 // augmented Lagrangian at (g, sg)
 auto aug = [&](const NumericVector& g, const NumericVector& sg)->double{
   for(int j = 0; j < J; ++j)
     if(g[j] < GFL_GMIN || g[j] > 2.0 || sg[j] <= 0.0) return R_PosInf;
   double val = nll_smooth(X, g, sg);
   if(!R_finite(val)) return R_PosInf;
   for(int k = 0; k < A; k++){
     double r = q[k]*(g[ea[k]] - g[eb[k]]) - u[k];
     val += s[k]*r + rho*rs[k]/2.0*r*r;
   }
   return val;
 };

 for(int iter = 0; iter < iter_max; iter++){

  for(int k = 0; k < A; k++) cq[k] = rho*rs[k]*q[k]*q[k];   // Hessian coefficient

  // ---------------- gamma-step: Fisher scoring with backtracking -------------
  double f0 = aug(gamma, sigma);
  for(int inner = 0; inner < inner_max; inner++){
   gr = gpd_grad_gamma(gamma, X, sigma);
   double gn2 = 0.0;
   for(int k = 0; k < A; k++){
     double v = s[k] + rho*rs[k]*(q[k]*(gamma[ea[k]] - gamma[eb[k]]) - u[k]);
     gr[ea[k]] += q[k]*v; gr[eb[k]] -= q[k]*v;
   }
   for(int j = 0; j < J; j++) gn2 += gr[j]*gr[j];
   if(gn2 < 1e-16) break;
   for(int j = 0; j < J; j++){
    double gp1 = gamma[j] + 1.0; if(std::fabs(gp1) < 1e-3) gp1 = 1e-3;
    W[j] = nj_v[j]/(gp1*gp1);
    dg[j] = W[j];
   }
   for(int k = 0; k < A; k++){ dg[ea[k]] += cq[k]; dg[eb[k]] += cq[k]; }

   // diagonally preconditioned CG on (W + sum_k cq_k * L_k) d = -gr
   double rz = 0.0, r0 = 0.0;
   for(int j = 0; j < J; j++){ dstep[j] = 0.0; rv[j] = -gr[j]; zv[j] = rv[j]/dg[j];
                               pv[j] = zv[j]; rz += rv[j]*zv[j]; r0 += rv[j]*rv[j]; }
   if(r0 > 0.0){
    for(int it = 0; it < cg_max; it++){
      for(int j = 0; j < J; j++) Ap[j] = W[j]*pv[j];
      for(int k = 0; k < A; k++){
        double dd = cq[k]*(pv[ea[k]] - pv[eb[k]]);
        Ap[ea[k]] += dd; Ap[eb[k]] -= dd;
      }
      double pAp = 0.0; for(int j = 0; j < J; j++) pAp += pv[j]*Ap[j];
      if(pAp <= 0) break;
      double al = rz/pAp, rr = 0.0;
      for(int j = 0; j < J; j++){ dstep[j] += al*pv[j]; rv[j] -= al*Ap[j]; rr += rv[j]*rv[j]; }
      if(rr <= cg_tol*cg_tol*r0) break;
      double rzn = 0.0;
      for(int j = 0; j < J; j++){ zv[j] = rv[j]/dg[j]; rzn += rv[j]*zv[j]; }
      double be = rzn/rz; rz = rzn;
      for(int j = 0; j < J; j++) pv[j] = zv[j] + be*pv[j];
    }
   }
   double dgd = 0.0; for(int j = 0; j < J; j++) dgd += dstep[j]*gr[j];
   double t = 1.0; bool ok = false;
   for(int ls = 0; ls < 40; ls++){
    for(int j = 0; j < J; j++){
      cand[j] = gamma[j] + t*dstep[j];
      if(cand[j] < GFL_GMIN) cand[j] = GFL_GMIN;     // projected step
    }
    double f1 = aug(cand, sigma);
    if(f1 <= f0 + 0.25*t*dgd){ f0 = f1; ok = true; break; }
    t *= 0.5;
   }
   if(!ok) break;
   double mv = 0.0;
   for(int j = 0; j < J; j++){
     mv = std::max(mv, std::fabs(cand[j] - gamma[j]));
     gamma[j] = cand[j];
   }
   if(mv < 1e-11) break;
  }

  // ---------------- sigma-step (second block of the joint update) ------------
  if(sigma_update == 1) sigma_step(X, gamma, sigma, 5);

  // ---------------- u-step, dual update and residuals ------------------------
  double rn = 0.0, rn_zero = 0.0, Ax = 0.0, c = 0.0, Ay_norm = 0.0, sn = 0.0;
  NumericVector s_vec(J, 0.0), Ay(J, 0.0);
  for(int k = 0; k < A; k++){
   int p = ea[k], qq = eb[k];
   double rk = rho*rs[k];
   double d  = q[k]*(gamma[p] - gamma[qq]);
   // Over-relaxation, Boyd et al. (2011) sec. 3.4.3: the u- and dual-updates see
   // alpha*d + (1-alpha)*u instead of d. alpha in (0,2) leaves the fixed point
   // unchanged and only alters the path; Boyd suggests 1.5-1.8. It matters here
   // because the dual has to grow from ~0 to pen_lambda*w_k before a fused edge
   // can separate, at a rate alpha*rho*d per iteration, and at large lambda that
   // bound is ~54 while d is of order 0.01.
   const double dh = (relax == 1.0) ? d : (relax*d + (1.0 - relax)*u[k]);
   double v  = dh + s[k]/rk;
   double thr = pen_lambda*w[k]/(q[k]*rk);
   double soft = std::max(std::fabs(v) - thr, 0.0);
   double un = (soft == 0.0) ? 0.0 : (v/std::fabs(v))*soft;
   double sn_k = s[k] + rk*(dh - un);
   double rc = (d - un)*(d - un);
   rn += rc;
   if(un == 0.0) rn_zero += rc;   // edge the soft threshold fused
   s_vec[p] -= rk*q[k]*(un - u[k]); s_vec[qq] += rk*q[k]*(un - u[k]);
   Ax += d*d; c += un*un;
   Ay[p] -= q[k]*sn_k; Ay[qq] += q[k]*sn_k;
   u[k] = un; s[k] = sn_k;
  }
  for(int j = 0; j < J; j++){ sn += s_vec[j]*s_vec[j]; Ay_norm += Ay[j]*Ay[j]; }
  r_norm = std::sqrt(rn); s_norm = std::sqrt(sn);
  r_fused = std::sqrt(rn_zero); r_free = std::sqrt(std::max(rn - rn_zero, 0.0));
  const double e_p = (eps_p > 0.0) ? eps_p : eps;
  const double e_d = (eps_d > 0.0) ? eps_d : eps;
  ep_primal = std::sqrt((double)A)*e_p + e_p*std::max(std::sqrt(Ax), std::sqrt(c));
  ep_dual   = std::sqrt((double)J)*e_d + e_d*std::sqrt(Ay_norm);

  if(trace || stop_rule == 1)
    partition_now(J, A, ea, eb, u, uf_par, uf_canon, tr_K, tr_nz, tr_fp);
  Khist[Kh_n % SBUF] = tr_K; ++Kh_n;   // SBUF, not SW: kspread reads modulo SBUF

  if(trace >= 2){
    std::vector<double> gs(J, 0.0); std::vector<int> gn(J, 0);
    for(int j = 0; j < J; ++j){ const int r = uf_par[j]; gs[r] += gamma[j]; gn[r] += 1; }
    for(int j = 0; j < J; ++j){ const int r = uf_par[j];
      gbar_trace(j, iter) = (gn[r] > 0) ? gs[r]/(double)gn[r] : gamma[j]; }
  }

  // recorded BEFORE the test, so the converging iteration is in the trace too
  if(trace){
    rho_trace(iter,0) = iter+1;    rho_trace(iter,1) = rho;
    rho_trace(iter,2) = r_norm;    rho_trace(iter,3) = s_norm;
    rho_trace(iter,4) = ep_primal; rho_trace(iter,5) = ep_dual;
    rho_trace(iter,6) = tr_K;      rho_trace(iter,7) = tr_nz;
    rho_trace(iter,8) = tr_fp;
    rho_trace(iter,9) = r_fused; rho_trace(iter,10) = r_free;
  }

  if(r_norm < ep_primal && s_norm < ep_dual){
    iter_used = iter+1; converged = true; stopped_by = 1; break; }

  const double ep_pri_relaxed = std::sqrt((double)A)*stop_eps_pri
                              + stop_eps_pri*std::max(std::sqrt(Ax), std::sqrt(c));
  const int dtol = std::max(stop_delta, (int)std::ceil(stop_delta_rel*(double)tr_K));

  // Exit 2: relaxed primal, TIGHT dual, short K window. The tight dual is what
  // rules out the spurious plateaus of the first few dozen iterations.
  if(stop_rule == 1 && Kh_n >= SW && iter+1 >= stop_minit
     && r_norm < ep_pri_relaxed && s_norm < ep_dual && kspread(SW) <= dtol){
    iter_used = iter+1; k_stable = true; stopped_by = 2; break; }

  // Exit 3: the grouping has been flat over a LONG window; the dual is NOT
  // required.
  //
  // At the top of the lambda path the dual residual never reaches its 1e-6
  // tolerance -- measured on the Section 5 design with rho_min = 64: at
  // lambda = 0.20764 and 0.44734 it held at 0.0% of the iterations from 100 to
  // 800, while the K window held at 82% and 80%. The dual is not converging
  // there and more iterations do not help; it oscillates. Requiring it only as a
  // filter against early plateaus is served just as well by a long window, since
  // those plateaus never last 300 iterations.
  //
  // Calibrated on the same run: at W_long = 300 this fires at lambda = 0.20764
  // on iteration 549 with K = 24, the value a 3000-iteration run converges to,
  // and the shape estimate then drifts by only 1.0e-04 over the remaining 250
  // iterations. At lambda = 0.44734 it correctly does NOT fire: K is still
  // climbing there (15, 16, 17, 18, 19, 20, 21, 22 over iterations 300-800) and
  // the longest flat run is 148. Shorter windows do fire there and cost 3e-02.
  if(stop_rule == 1 && Kh_n >= SWL && iter+1 >= stop_minit_long
     && r_norm < ep_pri_relaxed && kspread(SWL) <= dtol){
    iter_used = iter+1; k_stable = true; stopped_by = 3; break; }

  // Residual balancing, Boyd et al. (2011) sec. 3.4.1, after He et al. (2000):
  //   ||r|| > mu ||s||  ->  rho *= tau  ;  ||s|| > mu ||r||  ->  rho /= tau
  // Boyd's typical values are mu = 10 and tau = 2. This code passed 2 for BOTH,
  // i.e. the imbalance THRESHOLD was set to the step FACTOR, so rho moved on any
  // twofold imbalance. Both are arguments now so the choice can be measured.
  if(r_norm > rho_mu*s_norm)      { rho *= rho_tau; rho_up++; }
  else if(s_norm > rho_mu*r_norm) { rho /= rho_tau; rho_down++; }
  // A floor on rho. The iterations a fused edge needs before it can separate are
  // about pen_lambda*w_k/(alpha*rho*d), so they fall linearly in rho, and the
  // soft threshold pen_lambda*w_k/(q_k*rho) falls with it, which also reduces the
  // initial over-fusion. The cost is a stiffer gamma-subproblem: the Hessian
  // W + rho*D'D becomes Laplacian-dominated and the CG needs more iterations.
  if(rho < rho_min) rho = rho_min;
  if(rho < rho_lo) rho_lo = rho;
  if(rho > rho_hi) rho_hi = rho;
 }

 // ---- expand back to the full edge list --------------------------------------
 // Inactive edges are unpenalised, so their u is just the shape difference; that
 // is both the right warm start and a value that is generically nonzero, which
 // keeps them out of the "u == 0" grouping test.
 NumericVector U_full(L), S_full(L);
 for(int m = 0; m < L; m++){
   U_full[m] = gamma[(int)edge(m,0)-1] - gamma[(int)edge(m,1)-1];
   S_full[m] = 0.0;
 }
 for(int k = 0; k < A; k++){ U_full[act[k]] = u[k]/q[k]; S_full[act[k]] = q[k]*s[k]; }

 double wmin = 1.0;
 for(int k = 0; k < A; k++) if(w[k] < wmin) wmin = w[k];

 List result;
 result["gamma"] = gamma;
 result["scale"] = sigma;
 result["sparse"] = U_full;
 result["dual_var"] = S_full;
 result["primal"] = r_norm;
 result["dual"] = s_norm;
 result["eps_primal"] = ep_primal;
 result["eps_dual"] = ep_dual;
 result["eps"] = eps;
 result["rho_final"] = rho;
 result["lambda"] = lambda;
 result["relax"] = relax;
 result["rho_min"] = rho_min;   // the floor that was requested
 result["dual_seed"] = dual_seed;
 result["rho_lo"] = rho_lo;     // the smallest rho actually reached
 result["rho_hi"] = rho_hi;     // the largest
 result["rho_up"] = rho_up;
 result["rho_down"] = rho_down;
 result["rho_mu"] = rho_mu;
 result["rho_tau"] = rho_tau;
 if(trace) result["rho_trace"] = rho_trace;
 if(trace >= 2) result["gbar_trace"] = gbar_trace;
 result["iter_used"] = iter_used;
 result["converged"] = converged;    // Boyd's two-residual test
 result["k_stable"] = k_stable;      // stopped because the grouping settled
 result["stopped_by"] = stopped_by;  // 0 cap, 1 Boyd, 2 grouping, 3 grouping (long window)
 result["primal_fused"] = r_fused;
 result["primal_free"] = r_free;
 result["n_scale"] = n_scale;
 result["scad_a"] = scad_a;
 result["splitting"] = splitting;
 result["n_active"] = A;
 result["weight_min"] = (A > 0) ? wmin : NA_REAL;
 result["weight_n_zero"] = L - A;
 result["weight_all_one"] = (A > 0) && (wmin >= 1.0 - 1e-12);
 return result;
}

// [[Rcpp::export]]
double gpd_loss_sig(NumericVector s,
             ListOf<NumericVector> X,
             NumericVector gamma_est) {
  

  int J = s.size();
  double L_value = 0.0;

  for (int j = 0; j < J; ++j) {
    NumericVector xj = X[j];
    int nj = xj.size();
    double gj = gamma_est[j];
    double sj = s[j];
    double sum_log = 0.0;
    // logdens_gs returns -Inf outside the support, so an infeasible scale makes
    // the loss +Inf instead of the old finite value from clamping at 1e-6
    for (int i = 0; i < nj; ++i) {
      double d = logdens_gs(xj[i], gj, sj);
      if(!R_finite(d)) return R_PosInf;
      sum_log += d;
    }
    // accumulated once, outside the branch (it used to be subtracted twice
    // for the |gamma| < 0.005 case)
    L_value -= sum_log / nj;
  }

  return L_value;
}

// [[Rcpp::export]]
NumericVector gpd_grad_sig(NumericVector s,
             ListOf<NumericVector> X,
             NumericVector gamma_est) {
  

  int J = s.size();
  NumericVector gr_value(J);


  for (int j = 0; j < J; ++j) {
    NumericVector xj = X[j];
    int nj = xj.size();
    double gj = gamma_est[j];
    double sj = s[j];
    double sum_gr = 0.0;
    
    double val_1 = 1.0/sj;
    if(abs(gj)<0.005){
      for (int i = 0; i < nj; ++i) {
      double val_2 = xj[i]/pow(sj,2);
      sum_gr += val_1-val_2;
    }
      gr_value[j] =  sum_gr / nj;
    }else{
    for (int i = 0; i < nj; ++i) {
      double val_2 = (1/gj+1)*gj*(gj+1)*xj[i]/(sj*(sj+gj*(gj+1)*xj[i]));
      sum_gr += val_1-val_2;
    }
       gr_value[j] =  sum_gr / nj;
  }
  }
  return gr_value;
}


// [[Rcpp::export]]
double gpd_logL(ListOf<NumericVector> X,
             NumericVector g, NumericVector s) {
  

  int J = s.size();
  double L_value = 0.0;

  for (int j = 0; j < J; ++j) {
    NumericVector xj = X[j];
    int nj = xj.size();
    double gj = g[j];
    double sj = s[j];
    double sum_log = 0.0;
    // -Inf outside the support, so the BIC/AIC of an infeasible fit is +Inf and
    // that lambda can never be selected
    for (int i = 0; i < nj; ++i) {
      double d = logdens_gs(xj[i], gj, sj);
      if(!R_finite(d)) return R_PosInf;
      sum_log += d;
    }
    L_value -= sum_log;
  }

  return L_value;
}





