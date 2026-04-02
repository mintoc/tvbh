// Time-varying Beverton-Holt and Ricker code for bssm
// uses the template code from Jouni Helske "Non-linear models with bssm" vignette

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::interfaces(r, cpp)]]

// Unknown parameters theta:
// theta(0) = log(H)
// time-varying
// theta(1) = log(R_1)
// theta(2) = log q or p
// static
// theta(1) = lnq
// theta(2) = lnp

//-----------------------
// Priors on first state
//-----------------------
// static - irrelevant as all parameters in theta
// [[Rcpp::export]]
arma::vec a0_fn(const arma::vec& theta, const arma::vec& known_params) {
  arma::vec a0(1);
  a0(0) = 0.0;
  return a0;
}

// prior covariance matrix
// [[Rcpp::export]]
arma::mat P0_fn(const arma::vec& theta, const arma::vec& known_params) {
  arma::mat P1(1, 1);
  P1(0, 0) = 1e-9; // Or any small positive value
  return P1;
}

// time-varying
// [[Rcpp::export]]
arma::vec a1_fn(const arma::vec& theta, const arma::vec& known_params) {
  arma::vec a1(1);
  a1(0) = known_params(2);
  return a1;
}

// prior covariance matrix of alpha_1
// [[Rcpp::export]]
arma::mat P1_fn(const arma::vec& theta, const arma::vec& known_params) {
  arma::mat P1(1, 1, arma::fill::zeros);
  P1(0,0) = known_params(3);
  return P1;
}

// Function for the observational level standard deviation
// [[Rcpp::export]]
arma::mat H_fn(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  arma::mat H(1,1);
  H(0, 0) = exp(theta(0));
  return H;
}

// R for static
// [[Rcpp::export]]
arma::mat R0_fn(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, const arma::vec& known_params, const arma::mat& known_tv_params) {
  arma::mat R(1, 1);
  R(0, 0) = 1e-9; // Process error sd
  return R;
}

// R for qvary or pvary
// [[Rcpp::export]]
arma::mat R1_fn(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,  
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  arma::mat R(1, 1);
  R(0, 0) = exp(theta(1)); // Process error sd
  return R;
}

//-------------------------------
// Z functions for Beverton-Holt
//-------------------------------
// [[Rcpp::export]]
arma::vec Z_fn_bh_static(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,  
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(theta(1));
  double p = exp(theta(2));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  arma::vec tmp(1);
  tmp(0) = -log(p/q * (exp(q * tau) - 1.0) + exp(q * tau)/(fec * S));
  return tmp;
}

// [[Rcpp::export]]
arma::vec Z_fn_bh_qvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,  
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(alpha(0));
  double p = exp(theta(2));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  arma::vec tmp(1);
  tmp(0) = -log(p/q * (exp(q * tau) - 1.0) + exp(q * tau)/(fec * S));
  return tmp;
}

// [[Rcpp::export]]
arma::vec Z_fn_bh_pvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,  
  const arma::vec& known_params, const arma::mat& known_tv_params) {  
  double q = exp(theta(2));
  double p = exp(alpha(0));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);  
  arma::vec tmp(1);
  tmp(0) = -log(p/q * (exp(q * tau) - 1.0) + exp(q * tau)/(fec * S));
  return tmp;
}

//---------------------------------------
// Jacobian of Z functions Beverton-Holt
//---------------------------------------
// Jacobian for static (zero since no states vary)
// [[Rcpp::export]]
arma::vec Z_gn_bh_static(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,  
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  arma::vec Z_gn(1); 
  Z_gn(0) = 0.0;
  return Z_gn;
}

// [[Rcpp::export]]
arma::vec Z_gn_bh_qvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(alpha(0));
  double p = exp(theta(2));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  double eqt = exp(q * tau);
  double u = (p/q) * (eqt - 1.0) + (eqt / (fec * S));
  //arma::vec ddlnq = arma::vec(1).fill(0.);
  arma::vec Z_gn(1);
  Z_gn(0) = -(1/u) * (-(p/q) * (eqt - 1) + (p * tau * eqt) + (eqt * tau * q) / (fec * S));
  return Z_gn;
}

// [[Rcpp::export]]
arma::vec Z_gn_bh_pvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(theta(2));
  double p = exp(alpha(0));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  double eqt = exp(q * tau);
  double u = (p/q) * (eqt - 1.0) + (eqt / (fec * S));
  //arma::vec ddlnq = arma::vec(1).fill(0.);
  arma::vec Z_gn(1);
  Z_gn(0) = -(p / q) * (eqt - 1.0)/((p / q) * (eqt - 1.0) + eqt / (fec * S));
  return Z_gn;
}

//------------------------
// Z functions for Ricker
//------------------------
// static
// [[Rcpp::export]]
arma::vec Z_fn_ricker_static(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(theta(1));
  double p = exp(theta(2));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  arma::vec tmp(1);
  tmp(0) = log(fec) -q * tau + log(S) - p * tau * S; // Ricker form
  return tmp;
}

// [[Rcpp::export]]
arma::vec Z_fn_ricker_qvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,  
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(alpha(0));
  double p = exp(theta(2));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  arma::vec tmp(1);
  tmp(0) = log(fec) -q * tau + log(S) - p * tau * S; // Ricker form
  return tmp;
}

// [[Rcpp::export]]
arma::vec Z_fn_ricker_pvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,  
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(theta(2));
  double p = exp(alpha(0));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  arma::vec tmp(1);
  tmp(0) = log(fec) -q * tau + log(S) - p * tau * S; // Ricker form
  return tmp;
}

//---------------------------------------
// Jacobian of Z functions Ricker
//---------------------------------------
// Jacobian for static (zero since no states vary)
// [[Rcpp::export]]
arma::vec Z_gn_ricker_static(const unsigned int t, const arma::vec& alpha, const arma::vec& theta,
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  arma::vec Z_gn(1); 
  Z_gn(0) = 0.0;
  return Z_gn;
}

// [[Rcpp::export]]
arma::vec Z_gn_ricker_qvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(alpha(0));
  double p = exp(theta(2));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  arma::vec Z_gn(1);
  Z_gn(0) = -(q * tau);
  return Z_gn;
}

// [[Rcpp::export]]
arma::vec Z_gn_ricker_pvary(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  double q = exp(theta(2));
  double p = exp(alpha(0));
  double tau = known_params(0);
  double fec = known_params(1);
  double S = known_tv_params(t,0);
  arma::vec Z_gn(1);
  Z_gn(0) = -(p * tau * S);
  return Z_gn;
}


// T function
// [[Rcpp::export]]
arma::vec T_fn(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  arma::vec alpha_new(1,1);
  alpha_new = alpha(0);
  return alpha_new;
}

// Jacobian of T function
// [[Rcpp::export]]
arma::mat T_gn(const unsigned int t, const arma::vec& alpha, const arma::vec& theta, 
  const arma::vec& known_params, const arma::mat& known_tv_params) {
  arma::vec Tg(1,1);
  Tg(0,0) = 1.0;
  return Tg;
}

//--------
// Priors
//--------
// log-prior pdf for static - passing priors through theta
// [[Rcpp::export]]
double log_prior_pdf_static(const arma::vec& theta) {
  // access the R Global Environment
  Rcpp::Environment env = Rcpp::Environment::global_env();
  
  // read the R vector "known_params_static"
  // it must exist in your R workspace with this name
  Rcpp::NumericVector kp = env["known_params_static"];
  
  // theta(0) = log_H, theta(1) = logq, theta(2) = logp
  // kp mapping based on your previous R code:
  // kp[0]=logq_mu, kp[1]=logq_sd, kp[4]=logp_mu, kp[5]=logp_sd
  
  double prior_H = R::dunif(exp(theta(0)), 0.00001, 2.0, 1);
  double prior_logq = R::dnorm(theta(1), kp[2], kp[3], 1);
  double prior_logp = R::dnorm(theta(2), kp[4], kp[5], 1);

  // Return total log-density + Jacobian for log-transform
  return prior_H + theta(0) + prior_logq + prior_logp;
}

// log-prior pdf for theta either q or p vary
// [[Rcpp::export]]
double log_prior_pdf_p_or_qvary(const arma::vec& theta) {
  // access the R Global Environment
  Rcpp::Environment env = Rcpp::Environment::global_env();
  
  // wrap the R vector "known_params_static"
  // it must exist in your R workspace with this name
  Rcpp::NumericVector kp = env["known_params_q_or_p_vary"];
  
  // prior for log_H: U(0,2) on H
  double prior_H = R::dunif(exp(theta(0)), 0.0000001, 2.0, 1);
  // prior for log_R: U(0, 2) on R
  double prior_R = R::dunif(exp(theta(1)), 0.0000001, 2.0, 1);
  // prior on the log of the constant parameter
  double prior_logp_or_q = R::dnorm(theta(2), kp[4], kp[5], 1);
  // Jacobian terms: 
  double log_pdf = prior_H + prior_R + prior_logp_or_q + theta(0) + theta(1);  
  return log_pdf;
}

// Create pointers
// [[Rcpp::export]]
Rcpp::List create_xptrs() {
  
  // typedef for a pointer of nonlinear function of model equation returning vec (T, Z)
  typedef arma::vec (*nvec_fnPtr)(const unsigned int t, const arma::vec& alpha, 
				  const arma::vec& theta, const arma::vec& known_params, const arma::mat& known_tv_params);
  // typedef for a pointer of nonlinear function returning mat (Tg, Zg, H, R)
  typedef arma::mat (*nmat_fnPtr)(const unsigned int t, const arma::vec& alpha, 
				  const arma::vec& theta, const arma::vec& known_params, const arma::mat& known_tv_params);
  // typedef for a pointer returning a1
  typedef arma::vec (*a1_fnPtr)(const arma::vec& theta, const arma::vec& known_params);
  // typedef for a pointer returning P1
  typedef arma::mat (*P1_fnPtr)(const arma::vec& theta, const arma::vec& known_params);
  // typedef for a pointer of log-prior function
  typedef double (*prior_fnPtr)(const arma::vec& theta);
  
  return Rcpp::List::create(
    Rcpp::Named("a0_fn") = Rcpp::XPtr<a1_fnPtr>(new a1_fnPtr(&a0_fn)),
    Rcpp::Named("P0_fn") = Rcpp::XPtr<P1_fnPtr>(new P1_fnPtr(&P0_fn)),
    Rcpp::Named("a1_fn") = Rcpp::XPtr<a1_fnPtr>(new a1_fnPtr(&a1_fn)),
    Rcpp::Named("P1_fn") = Rcpp::XPtr<P1_fnPtr>(new P1_fnPtr(&P1_fn)),
    Rcpp::Named("H_fn") = Rcpp::XPtr<nmat_fnPtr>(new nmat_fnPtr(&H_fn)),
    Rcpp::Named("R0_fn") = Rcpp::XPtr<nmat_fnPtr>(new nmat_fnPtr(&R0_fn)),
    Rcpp::Named("R1_fn") = Rcpp::XPtr<nmat_fnPtr>(new nmat_fnPtr(&R1_fn)),    
    Rcpp::Named("Z_fn_bh_static") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_fn_bh_static)),
    Rcpp::Named("Z_fn_bh_qvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_fn_bh_qvary)),
    Rcpp::Named("Z_fn_bh_pvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_fn_bh_pvary)),
    Rcpp::Named("Z_gn_bh_static") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_gn_bh_static)),
    Rcpp::Named("Z_gn_bh_qvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_gn_bh_qvary)),
    Rcpp::Named("Z_gn_bh_pvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_gn_bh_pvary)),
    Rcpp::Named("Z_fn_ricker_static") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_fn_ricker_static)),
    Rcpp::Named("Z_fn_ricker_qvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_fn_ricker_qvary)),
    Rcpp::Named("Z_fn_ricker_pvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_fn_ricker_pvary)),
    Rcpp::Named("Z_gn_ricker_static") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_gn_ricker_static)),
    Rcpp::Named("Z_gn_ricker_qvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_gn_ricker_qvary)),
    Rcpp::Named("Z_gn_ricker_pvary") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&Z_gn_ricker_pvary)),
    Rcpp::Named("T_fn") = Rcpp::XPtr<nvec_fnPtr>(new nvec_fnPtr(&T_fn)),
    Rcpp::Named("T_gn") = Rcpp::XPtr<nmat_fnPtr>(new nmat_fnPtr(&T_gn)),
    Rcpp::Named("log_prior_pdf_static") = Rcpp::XPtr<prior_fnPtr>(new prior_fnPtr(&log_prior_pdf_static)),
    Rcpp::Named("log_prior_pdf_p_or_qvary") = Rcpp::XPtr<prior_fnPtr>(new prior_fnPtr(&log_prior_pdf_p_or_qvary)));
}
