#include <RcppArmadillo.h>
#include <Rmath.h> // R::pnorm

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat uniform_cor(int n, int d, double rho=0) {
  
  arma::mat Y = arma::randn(n,d); 
  arma::mat X(n,d);
  arma::mat U(n,d);
  
  for(int j=0; j<d; j++){
  // The first column starts the AR(1) chain, so it is standard normal.
  if(j==0){ X.col(0) = Y.col(0); }
  if(j>0){  X.col(j) = rho*X.col(j-1)+ std::sqrt(1-rho*rho)*Y.col(j);}
  U.col(j) = 0.5 * (1 + arma::erf(X.col(j) / std::sqrt(2.0)));
  }
   
   return U;
}


// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List simu_data(int n, arma::vec gamma, arma::vec sigma, double period=200.0, double rho=0) {

  int J = gamma.n_elem;
  arma::mat U = uniform_cor(n, J, rho);  // Uは n行J列
  arma::mat Data(n, J);
  arma::vec rl(J);
  double p =1/period;
  for(int j = 0; j < J; j++){
    if(fabs(gamma[j])>0){
    Data.col(j) = sigma[j]/((1+gamma[j])*gamma[j]) * (arma::pow(1.0-U.col(j), -gamma[j]) - 1.0);
    rl[j] =sigma[j]/(gamma[j]*(gamma[j]+1))*(pow(p,-gamma[j])-1);  
  }else{
     Data.col(j) = -sigma[j]*log(1-U.col(j));
     rl[j] =sigma[j]*log(1/p);
   }
  
    }
 
  Rcpp::List Result;
  Result["Data"] = Data;
  Result["rl"] =rl;
  return Result;
}



// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
using namespace Rcpp;

// Acklam の近似による正規逆CDF
double norm_inv(double p) {
  static const double a1 = -3.969683028665376e+01;
  static const double a2 = 2.209460984245205e+02;
  static const double a3 = -2.759285104469687e+02;
  static const double a4 = 1.383577518672690e+02;
  static const double a5 = -3.066479806614716e+01;
  static const double a6 = 2.506628277459239e+00;

  static const double b1 = -5.447609879822406e+01;
  static const double b2 = 1.615858368580409e+02;
  static const double b3 = -1.556989798598866e+02;
  static const double b4 = 6.680131188771972e+01;
  static const double b5 = -1.328068155288572e+01;

  static const double c1 = -7.784894002430293e-03;
  static const double c2 = -3.223964580411365e-01;
  static const double c3 = -2.400758277161838e+00;
  static const double c4 = -2.549732539343734e+00;
  static const double c5 = 4.374664141464968e+00;
  static const double c6 = 2.938163982698783e+00;

  static const double d1 = 7.784695709041462e-03;
  static const double d2 = 3.224671290700398e-01;
  static const double d3 = 2.445134137142996e+00;
  static const double d4 = 3.754408661907416e+00;

  double q, r;
  if (p < 0 || p > 1) {
    return NAN;
  } else if (p == 0) {
    return -INFINITY;
  } else if (p == 1) {
    return INFINITY;
  } else if (p < 0.02425) {
    // Lower region. The whole numerator, including + c6, is divided by the
    // denominator; without the outer parentheses "+ c6 / (...)" binds first.
    q = sqrt(-2*log(p));
    return (((((c1*q + c2)*q + c3)*q + c4)*q + c5)*q + c6) /
           ((((d1*q + d2)*q + d3)*q + d4)*q + 1.0);
  } else if (p > 1 - 0.02425) {
    // Upper region: same quotient as the lower region, negated as a whole.
    q = sqrt(-2*log(1-p));
    return -( (((((c1*q + c2)*q + c3)*q + c4)*q + c5)*q + c6) /
              ((((d1*q + d2)*q + d3)*q + d4)*q + 1.0) );
  } else {
    // Central region
    q = p - 0.5;
    r = q*q;
    return (((((a1*r + a2)*r + a3)*r + a4)*r + a5)*r + a6)*q /
           (((((b1*r + b2)*r + b3)*r + b4)*r + b5)*r + 1.0);
  }
}

// GPD逆CDF
double gpd_inv(double q, double sigma, double gamma) {
  if (gamma != 0) {
    return sigma/(gamma*(gamma+1)) * (pow(1 - q, -gamma) - 1);
  } else {
    return -sigma * log(1 - q);
  }
}

// [[Rcpp::export]]
arma::vec mixed_gpd(int n, double u, double sigma, double gamma, arma::vec U) {
  
  arma::vec X(n);
  double p_norm = 0.5 * (1.0 + erf(u / sqrt(2.0))); // Φ(u)

  for (int i = 0; i < n; i++) {
    if (U[i] <= p_norm) {
      X[i] = norm_inv(U[i]); // body (標準正規)
    } else {
      double q = (U[i] - p_norm) / (1 - p_norm);
      X[i] = u + gpd_inv(q, sigma, gamma); // tail
    }
  }

  return X;
}

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List simu_data2(int n, double u, arma::vec gamma, arma::vec sigma, double rho=0,double period=200.0) {

  int J = gamma.n_elem;
  arma::mat U = uniform_cor(n, J, rho);  // Uは n行J列
  arma::mat Data(n, J);
  arma::vec rl(J);
  double p_norm = 0.5 * (1.0 + std::erf(u / std::sqrt(2.0))); // Φ(u)
  double p =1/period*1/(1-p_norm);
  for(int j = 0; j < J; j++){
    if(fabs(gamma[j])>0){
    Data.col(j) = mixed_gpd(n, u, sigma[j], gamma[j], U.col(j));
    rl[j] =u + sigma[j]/(gamma[j]*(gamma[j]+1))*(pow(p,-gamma[j])-1);  
  }else{
    Data.col(j) = mixed_gpd(n, u, sigma[j], 0.0, U.col(j));
     rl[j] =u + sigma[j]*std::log(1/p);
   }
  
    }
 
  Rcpp::List Result;
  Result["Data"] = Data;
  Result["rl"] =rl;
  return Result;
}


