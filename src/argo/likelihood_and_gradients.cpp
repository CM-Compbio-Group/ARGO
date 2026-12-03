#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// define a cache to store variables shared between the two functions
struct ARGOcache{
  arma::vec last_par;
  std::string last_fit_KERNEL;
  bool last_fit_INTERCEPT;
  
  arma::mat K_kernel;
  arma::mat K_obs;
  arma::mat K_chol;
  arma::mat K_inv;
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
                       const int N,
                       const std::string KERNEL,
                       const bool FIT_RANDOM_INTERCEPT){
  
  if(arma::approx_equal(par, cache.last_par, "absdiff", 0.0)
     && KERNEL==cache.last_fit_KERNEL 
       && FIT_RANDOM_INTERCEPT==cache.last_fit_INTERCEPT){
    return;
  }
  
  cache.last_par=par;
  cache.last_fit_KERNEL=KERNEL;
  cache.last_fit_INTERCEPT=FIT_RANDOM_INTERCEPT;
  
  int p=par.n_elem; //no. of parameters
  double bw=std::exp(par(0));
  double sigma_f=std::exp(par(1));
  double sigma_d=FIT_RANDOM_INTERCEPT ? std::exp(par(2)): 0;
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
  }else{
    Rcpp::stop("Unknown KERNEL:"+ KERNEL);
  }
  
  arma::mat K_full = arma::kron(B, cache.K_kernel);
  cache.K_obs = K_full.submat(obs_idx, obs_idx);
  arma::vec diag_noise=arma::kron(arma::square(sigma_n.elem(noise_diag)), arma::ones(N));
  arma::mat K = cache.K_obs;
  K.diag() += diag_noise.elem(obs_idx) + 1e-6;
  if(FIT_RANDOM_INTERCEPT){
    K += std::pow(sigma_d,2)*cov_donor;
  }
  
  cache.K_inv=arma::inv_sympd(K);
  cache.K_chol=arma::chol(K);
  cache.v=arma::solve(arma::trimatl(cache.K_chol.t()), y_);
  
}

// [[Rcpp::export]]
double nll(const arma::vec& par, 
           const arma::mat& dist_,
           const arma::mat& sq_dist_,
           const arma::vec& y_,
           const arma::mat& B,
           const arma::mat& cov_donor,
           const arma::uvec& noise_diag,
           const std::vector<arma::uvec> noise_groups,
           const arma::uvec& obs_idx,
           const int N,
           const double LAMBDA,
           const std::string KERNEL,
           const bool FIT_RANDOM_INTERCEPT
           ){
  
  update_ARGO_cache(par,dist_,sq_dist_,y_,B,cov_donor,noise_diag,obs_idx,N,KERNEL,FIT_RANDOM_INTERCEPT);
  
  int p=par.n_elem; 
  int n_obs=y_.n_elem;
  arma::vec sigma_n=arma::exp(par.subvec(3,p-1));
  
  double log_det_K=2*arma::sum(arma::log(cache.K_chol.diag()));
    
  double t1=0.5*arma::dot(cache.v, cache.v);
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
                    const std::vector<arma::uvec> noise_groups,
                    const arma::uvec& obs_idx,
                    const int N,
                    const double LAMBDA,
                    const std::string KERNEL,
                    const bool FIT_RANDOM_INTERCEPT){
  
  update_ARGO_cache(par,dist_,sq_dist_,y_,B,cov_donor,noise_diag,obs_idx,N,KERNEL,FIT_RANDOM_INTERCEPT);
  
  int p=par.n_elem;
  int n_obs=y_.n_elem;
  arma::vec gradients(p, arma::fill::zeros);
  
  double bw=std::exp(par(0));
  double sigma_f=std::exp(par(1));
  double sigma_d=FIT_RANDOM_INTERCEPT? std::exp(par(2)) : 0;
  arma::vec sigma_n=arma::exp(par.subvec(3,p-1));
  
  double bw2=std::pow(bw, 2);
  double sf2=std::pow(sigma_f,2);
  
  arma::mat dKbw;
  //define kernel matrix
  if (KERNEL=="RBF"){
    dKbw=cache.K_kernel % sq_dist_ / (std::pow(bw, 3));
  } else if(KERNEL=="Matern3"){
    arma::mat matern_exp=std::sqrt(3)*dist_/bw;
    dKbw=sf2*arma::exp(-matern_exp) % (3*sq_dist_) / std::pow(bw,3);
  }else if(KERNEL=="Matern5"){
    arma::mat matern_exp=std::sqrt(5)*dist_/bw;
    dKbw=sf2/(3*bw) * arma::exp(-matern_exp) % (5*sq_dist_ / bw2) % (1+matern_exp);
  }else{
    Rcpp::stop("Unknown KERNEL:"+ KERNEL);
  }
  
 
  arma::vec alpha=arma::solve(arma::trimatu(cache.K_chol), cache.v);
  arma::mat P=alpha*alpha.t() - cache.K_inv;
  
  arma::mat bwTemp=arma::kron(B, dKbw).eval().submat(obs_idx, obs_idx);
  gradients(0)= -0.5*arma::accu(P % bwTemp); // no need to transpose
  
  gradients(1)= -1/sigma_f * arma::accu(P % cache.K_obs); // no need to transpose since K_obs is symmetric
  
  
  gradients(2)=FIT_RANDOM_INTERCEPT ? (-sigma_d*arma::accu(P % cov_donor)) : 0;
  
  int n_full=B.n_rows*N;
  arma::vec diag_P_full(n_full, arma::fill::zeros);
  diag_P_full.elem(obs_idx)=P.diag();
  for(arma::uword j=0; j < sigma_n.n_elem; ++j){
    double sigma=sigma_n(j);
    gradients(3+j) = -sigma*arma::sum(diag_P_full.elem(noise_groups[j])) +
      2*LAMBDA*sigma;
  }
  
  gradients=gradients % arma::exp(par);
  return Rcpp::NumericVector(gradients.begin(), gradients.end());
}
