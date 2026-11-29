#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// [[Rcpp::export]]
arma::vec ARGO_get_posterior_predictive(
    const arma::vec& par, 
    const int N,
    const arma::mat& dist_,
    const arma::mat& sq_dist_,
    const arma::vec& y_,
    const arma::mat& B,
    const arma::mat& W,
    const arma::mat& cov_donor,
    const arma::uvec& noise_diag,
    const arma::uvec& obs_idx,
    const std::string KERNEL,
    const bool FIT_DONOR
){
  // get posterior predictive GP curves for the features given parameter estimates
  int p=par.n_elem; //no. of parameters
  double bw=std::exp(par(0));
  double sigma_f=std::exp(par(1));
  double sigma_d=FIT_DONOR ? std::exp(par(2)): 0;
  arma::vec sigma_n=arma::exp(par.subvec(3,p-1));
  
  double sf2=std::pow(sigma_f,2);
  double bw2=std::pow(bw, 2);
  
  arma::mat K_kernel;
  if (KERNEL=="RBF"){
    K_kernel=sf2*arma::exp(-0.5*sq_dist_ / bw2);
  } else if(KERNEL=="Matern3"){
    arma::mat matern_exp=std::sqrt(3)*dist_/bw;
    K_kernel=sf2*(1+matern_exp) % arma::exp(-matern_exp);
  }else if(KERNEL=="Matern5"){
    arma::mat matern_exp=std::sqrt(5)*dist_/bw;
    K_kernel=sf2*(1+matern_exp+5*sq_dist_/(3*bw2)) % arma::exp(-matern_exp);
  }
  
  arma::mat K=arma::kron(B, K_kernel).eval().submat(obs_idx,obs_idx);
  arma::vec diag_noise=arma::kron(arma::square(sigma_n.elem(noise_diag)), arma::ones(N));
  K.diag() += diag_noise.elem(obs_idx) + 1e-6;
  if(FIT_DONOR){
    K += std::pow(sigma_d,2)*cov_donor;
  }
  
  arma::mat U=arma::chol(K);
  arma::vec alpha=arma::solve(arma::trimatu(U), arma::solve(arma::trimatl(U.t()), y_));
  
  
  
  
}
  
// [[Rcpp::export]]
List ARGO_contrast_test(
    const arma::vec& par, 
    const arma::vec& contrast_vec,
    const arma::mat& dist_,
    const arma::mat& sq_dist_,
    const arma::vec& y_,
    const arma::mat& cc,
    const arma::mat& B,
    const arma::mat& W,
    const arma::mat& cov_donor,
    const arma::uvec& noise_diag,
    const arma::uvec& obs_idx,
    const int N,
    const std::string KERNEL,
    const bool FIT_DONOR
){
  // Rcpp implementation for computing the test statistic for given contrast vector
  
  int p=par.n_elem; //no. of parameters
  double bw=std::exp(par(0));
  double sigma_f=std::exp(par(1));
  double sigma_d=FIT_DONOR ? std::exp(par(2)): 0;
  arma::vec sigma_n=arma::exp(par.subvec(3,p-1));
  
  double sf2=std::pow(sigma_f,2);
  double bw2=std::pow(bw, 2);
  
  arma::mat K_kernel;
  if (KERNEL=="RBF"){
    K_kernel=sf2*arma::exp(-0.5*sq_dist_ / bw2);
  } else if(KERNEL=="Matern3"){
    arma::mat matern_exp=std::sqrt(3)*dist_/bw;
    K_kernel=sf2*(1+matern_exp) % arma::exp(-matern_exp);
  }else if(KERNEL=="Matern5"){
    arma::mat matern_exp=std::sqrt(5)*dist_/bw;
    K_kernel=sf2*(1+matern_exp+5*sq_dist_/(3*bw2)) % arma::exp(-matern_exp);
  }
  
  arma::mat S22_H1=arma::kron(B, K_kernel).eval().submat(obs_idx,obs_idx);
  arma::vec diag_noise=arma::kron(arma::square(sigma_n.elem(noise_diag)), arma::ones(N));
  S22_H1.diag() += diag_noise.elem(obs_idx) + 1e-6;
  if(FIT_DONOR){
    S22_H1 += std::pow(sigma_d,2)*cov_donor;
  }
  
  arma::vec w_c= W * contrast_vec;
  arma::mat C = arma::kron(w_c.t(), K_kernel).eval().cols(obs_idx); 
  arma::mat S22_U=arma::chol(S22_H1);
  
  arma::mat A_c = arma::solve(arma::trimatu(S22_U), arma::solve(arma::trimatl(S22_U.t()), C.t())).t();  
  
  arma::vec test_statistic= A_c * y_;
  arma::mat W_null=cc*W.t();
  arma::mat B_contrast=W_null.t()*W_null;
  
  arma::mat S22_H0=S22_H1 - arma::kron((B - B_contrast), K_kernel).eval().submat(obs_idx, obs_idx);
  arma::mat cov_statistic=A_c * S22_H0 * A_c.t();
  
  return List::create(
    _["test_statistic"]=test_statistic,
    _["cov_statistic"]=cov_statistic
  );
  
}

// [[Rcpp::export]]
double compute_analytic_pval(const arma::mat& cov_statistic, 
                             const arma::vec& test_statistic,
                             double var_explained=0.99,
                             double ridge_penalty=1e-4){
  
  arma::vec eigval;
  arma::mat eigvec;
  
  arma::eig_sym(eigval, eigvec, cov_statistic);
  
  eigval = arma::reverse(eigval);
  eigvec=arma::fliplr(eigvec);
  
  arma::vec cum_var=arma::cumsum(eigval) / arma::accu(eigval);
  arma::uword K = arma::accu(cum_var <= var_explained);
  
  if(K == 0) K=1;
  arma::vec lambda_vals=eigval.head(K);
  arma::mat phi=eigvec.head_cols(K);
  arma::vec phi_g= phi.t()*test_statistic;
  
  double dobs= arma::accu(arma::square(phi_g)/ (lambda_vals + ridge_penalty));
  double ln_p=R::pchisq(dobs, static_cast<double>(K), 0, 1);
  double log10_p = ln_p/std::log(10.0);
  return -log10_p;
}

// [[Rcpp::export]]
arma::vec KLT_conf_band_scheffe(const arma::mat& cov_statistic,
                         double var_explained=0.99,
                         double conf_level=0.99){
  arma::vec eigval;
  arma::mat eigvec;
  arma::eig_sym(eigval, eigvec, cov_statistic);
  eigval=arma::reverse(eigval);
  eigvec=arma::fliplr(eigvec);
  eigval=arma::clamp(eigval, 0.0, arma::datum::inf);
  
  arma::vec cum_var=arma::cumsum(eigval)/arma::accu(eigval);
  arma::uword K=arma::accu(cum_var <= var_explained);
  if(K==0) K=1;
  
  double thresh=R::qchisq(conf_level, K, 1, 0);
  
  arma::vec op_norm=arma::square(eigvec.head_cols(K))*eigval.head(K);
  arma::vec band=std::sqrt(thresh)*arma::sqrt(op_norm);
  return band;
}

// [[Rcpp::export]]
arma::vec KLT_conf_band_mc(const arma::mat& cov_statistic, 
                           double var_explained=0.99,
                           double conf_level=0.99,
                           int n_samples=1e4){
  
  //replace U*sqrt(\lambda) operation with element-wise multiplication of two
  // row vectors
  arma::vec eigval;
  arma::mat eigvec;
  arma::eig_sym(eigval, eigvec, cov_statistic);
  eigval=arma::clamp(arma::reverse(eigval), 0.0, arma::datum::inf);
  eigvec=arma::fliplr(eigvec);
  
  arma::vec cum_var=arma::cumsum(eigval)/arma::accu(eigval);
  arma::uword K=arma::accu(cum_var <= var_explained);
  if(K==0) K=1;
  
  double thresh=R::qchisq(conf_level, K, 1, 0);
  arma::mat U_scaled=eigvec.head_cols(K).each_row() % arma::sqrt(eigval.head(K).t()); 
  // we want the diagonal std deviation terms: sqrt(diag(U \lambda U^T))
  arma::vec sd_pointwise=arma::sqrt(arma::sum(arma::square(U_scaled), 1));
  
  //draw std normal variables
  arma::mat Z=arma::randn<arma::mat>(K, n_samples);
  arma::mat G=U_scaled*Z;
  
  // standardize statistic by point-wise sd terms
  G.each_col() /= sd_pointwise;
  arma::rowvec sup_stats=arma::max(abs(G), 0); //max over all observation points
  
  arma::vec P={conf_level};
  double c_alpha=arma::as_scalar(arma::quantile(sup_stats, P)); // level 1-\alpha quantile
  
  arma::vec band=c_alpha * sd_pointwise;
  return band;
}



