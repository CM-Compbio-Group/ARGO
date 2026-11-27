#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// define a cache to store variables shared between the two functions
struct ARGOcache{
  arma::vec last_par;
  
  arma::mat K_kernel;
  arma::mat K_obs;
  arma::mat U;
  arma::vec v;
};

static ARGOcache cache;

void update_ARGO_cache(const arma::vec& par, 
                       const arma::mat& dist_,
                       const arma::mat& sq_dist_,
                       const arma::vec& y_,
                       const arma::mat& B,
                       const arma::mat& cov_donor,
                       const arma::uvec& noise_diag,
                       const arma::uvec& obs_idx,
                       const std::string KERNEL,
                       const bool FIT_DONOR){
  
  if(arma::approx_equal(par, cache.last_par, "absdiff", 0.0)){
    return;
  }
  
  cache.last_par=par;
  
  int p=par.n_elem; //no. of parameters
  int n_obs=y_.n_elem;
  double bw=std::exp(par(0));
  double sigma_f=std::exp(par(1));
  double sigma_d=FIT_DONOR ? std::exp(par(2)): 0;
  arma::vec sigma_n=arma::exp(par.subvec(3,p-1));
  
  double sf2=std::pow(sigma_f,2);
  double bw2=std::pow(bw, 2);
  
  //define kernel matrix
  if (KERNEL=="RBF"){
    cache.K_kernel=sf2*arma::exp(-0.5*sq_dist_ / bw2);
  } else if(KERNEL=="Matern3"){
    arma::mat matern_exp=std::sqrt(3)*dist_/bw;
    cache.K_kernel=sf2*(1+matern_exp) % arma::exp(-matern_exp);
  }else if(KERNEL=="Matern5"){
    arma::mat matern_exp=std::sqrt(5)*dist_/bw;
    cache.K_kernel=sf2*(1+matern_exp+5*sq_dist_/(3*bw2)) % arma::exp(-matern_exp);
  }
  
  arma::mat K_full = arma::kron(B, cache.K_kernel);
  cache.K_obs = K_full.submat(obs_idx, obs_idx);
  arma::vec diag_noise=arma::kron(arma::square(sigma_n.elem(noise_diag)), arma::ones(N));
  arma::mat K = cache.K_obs;
  K.diag() += diag_noise.elem(obs_idx) + 1e-6;
  if(FIT_DONOR){
    K += std::pow(sigma_d,2)*cov_donor;
  }
  
  cache.U=arma::chol(K);
  cache.v=arma::solve(arma::trimatl(cache.U.t()), y_);
  
}

// [[Rcpp::export]]
double nll(const arma::vec& par, 
           const arma::mat& dist_,
           const arma::mat& sq_dist_,
           const arma::vec& y_,
           const arma::mat& B,
           const arma::mat& cov_donor,
           const arma::uvec& noise_diag,
           const arma::uvec& obs_idx,
           const int N,
           const double LAMBDA,
           const std::string KERNEL,
           const bool FIT_DONOR
           ){
  
  // don't need projection matrix; can directly subset the cov kernel to observed data
  // std:: for scalars; 
  // arma:: for vectors and matrices
  // unload parameter values
  
  update_ARGO_cache(par, dist_, sq_dist_, y_,B,cov_donor,noise_diag,obs_idx,KERNEL,FIT_DONOR);
  
  
  arma::mat K_full=arma::kron(B, K_kernel);
  arma::vec diag_noise=arma::kron(arma::square(sigma_n.elem(noise_diag)), arma::ones(N));
  K_full.diag() += diag_noise;
  arma::mat K =K_full.submat(obs_idx, obs_idx);
  if(FIT_DONOR){
    K += std::pow(sigma_d,2)*cov_donor;
  }
  K.diag() += 1e-6; //add jitter term  
    
  
  arma::mat U=arma::chol(K);
  arma::vec v=arma::solve(arma::trimatl(U.t()), y_);
  double log_det_K=2*arma::sum(arma::log(U.diag()));
    
  double t1=0.5*arma::dot(v, v);
  double t2=0.5*n_obs*std::log(2*arma::datum::pi);
  double t3=0.5*log_det_K;
  double reg=LAMBDA*arma::sum(arma::square(sigma_n));
  
  return (t1+t2+t3+reg);
}

//[[Rcpp::export]]
Rcpp::NumericVector gradients(const arma::vec& par, 
                    const arma::mat& dist_,
                    const arma::mat& sq_dist_,
                    const arma::vec& y_,
                    const arma::mat& B,
                    const arma::mat& cov_donor,
                    const arma::uvec& noise_diag,
                    const arma::uvec& obs_idx,
                    const int N,
                    const double LAMBDA,
                    const std::string KERNEL,
                    const bool FIT_DONOR){
  
  int p=par.n_elem;
  int n_obs=y_.n_elem;
  arma::vec gradients(p, arma::fill::zeros);
  
  double bw=std::exp(par(0));
  double sigma_f=std::exp(par(1));
  double sigma_d=FIT_DONOR? std::exp(par(2)) : 0;
  arma::vec sigma_n=arma::exp(par.subvec(3,p-1));
  
  double bw2=std::pow(bw, 2);
  double sf2=std::pow(sigma_f,2);
  
  arma::mat K_kernel;
  arma::mat dKbw;
  //define kernel matrix
  if (KERNEL=="RBF"){
    K_kernel=sf2*arma::exp(-0.5*sq_dist_ / bw2);
    dKbw=K_kernel % sq_dist_ / (std::pow(bw, 3));
  } else if(KERNEL=="Matern3"){
    arma::mat matern_exp=std::sqrt(3)*dist_/bw;
    K_kernel=sf2*(1+matern_exp) % arma::exp(-matern_exp);
    dKbw=sf2*arma::exp(-matern_exp) % (3*sq_dist_) / std::pow(bw,3);
  }else if(KERNEL=="Matern5"){
    arma::mat matern_exp=std::sqrt(5)*dist_/bw;
    K_kernel=sf2*(1+matern_exp+5*sq_dist_/(3*bw2)) % arma::exp(-matern_exp);
    dKbw=sf2/(3*bw) * arma::exp(-matern_exp) % (5*sq_dist_ / bw2) % (1+matern_exp);
  }
  
  arma::mat K_full = arma::kron(B, K_kernel);
  arma::mat K_obs = K_full.submat(obs_idx, obs_idx);
  arma::vec diag_noise=arma::kron(arma::square(sigma_n.elem(noise_diag)), arma::ones(N));
  arma::mat K = K_obs;
  K.diag() += diag_noise.elem(obs_idx) + 1e-6;
  if(FIT_DONOR){
    K += std::pow(sigma_d,2)*cov_donor;
  }
  
  arma::mat U=arma::chol(K);
  arma::vec v=arma::solve(arma::trimatl(U.t()), y_);
  arma::vec alpha=arma::solve(arma::trimatu(U), v);
  arma::mat U_inv=arma::inv(arma::trimatu(U));
  arma::mat P=alpha*alpha.t() - U_inv*U_inv.t();
  
  // arma::mat P=U_inv * (v * v.t() - arma::eye(n_obs, n_obs)) * U_inv.t();
  // arma::mat P_full=projection.t() * P * projection;
  
  arma::mat bwTemp=arma::kron(B, dKbw).eval().submat(obs_idx, obs_idx);
  gradients(0)= -0.5*arma::accu(P % bwTemp); // no need to transpose
  
  gradients(1)= -1/sigma_f * arma::accu(P % K_obs); // no need to transpose since K_obs is symmetric
  
  
  gradients(2)=FIT_DONOR ? (-sigma_d*arma::accu(P % cov_donor)) : 0;
  
  arma::vec diag_P_full(K_full.n_rows, arma::fill::zeros);
  diag_P_full.elem(obs_idx)=P.diag();
  for(arma::uword j=0; j < sigma_n.n_elem; ++j){
    double sigma=sigma_n(j);
    arma::uvec slide_mask= arma::repelem((noise_diag == j), N, 1);
    gradients(3+j) = -sigma*arma::sum(diag_P_full.elem(arma::find(slide_mask))) + 
      2*LAMBDA*sigma;
  }
  
  gradients=gradients % arma::exp(par);
  return Rcpp::NumericVector(gradients.begin(), gradients.end());
}
