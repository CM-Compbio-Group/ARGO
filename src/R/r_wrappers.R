#' fit GP params for the given feature through optimization. 
#' 
#' @description
#' Solve optimization problem using box constraints and return fits
#' 
#' @details
#' Theoretical likelihood and gradient functions for GP kernels are used to fit
#' optimal bandwidth and noise parameters. Author defines the specific GP kernel 
#' to fit to data, regularization for condition-specific noise terms, and whether
#' to fit donor specific random intercepts in model. We use the L-BFGS-B algorithm
#' with upper and lower bounds for each parameter to find optimal fits. 
#' 
#' @param feature name to feature to fit
#' @param LAMBDA regularization term for condition-specific noise terms

fit_gp_param <- function(FEATURE,
                         argo_env,
                         LAMBDA=1.0
                     ){
  
  if(!exists(".cpp_loaded", envir=.GlobalEnv)){
    Rcpp::sourceCpp('src/argo/likelihood_and_gradients.cpp')
    Rcpp::sourceCpp('src/argo/contrast_test.cpp')
    assign(".cpp_loaded", TRUE, envir=.GlobalEnv)
  }
  if(!(is.character(FEATURE))){
    stop('Type Error: FEATURE must be a string')
  }
  if(is.na(match(FEATURE, colnames(argo_env$counts)))){
    stop('Value Error: FEATURE must be in counts matrix')
  }
  if(!(is.character(argo_env$KERNEL))){
    stop('Type Error: KERNEL must be a string')
  }
  if(!(argo_env$KERNEL %in% c('RBF', 'Matern3', 'Matern5'))){
    stop('Value Error : KERNEL must be one of RBF, Matern3 or Matern5')
  }
  if(!is_logical(argo_env$FIT_RANDOM_INTERCEPT)){
    stop('Type Error: FIT_RANDOM_INTERCEPT must be boolean')
  }
  if(!is_double(LAMBDA)){
    stop('Type Error: LAMBDA must be numeric')
  }
  
  min_log_bw <- -4.594 # log(min(dist(argo_env$coords)) * 0.5)
  max_log_bw <- log(7)
  feature_vec <- argo_env$counts[, FEATURE]
  # randomly initialize likelihood parameters 
  log_bw <- runif(1, log(.1), log(.5))
  # compute empirical variation by condition group
  emp_sd <- tapply(feature_vec, argo_env$metadata$condition, sd, na.rm = T)
  log_sigma_f <-  log(mean(emp_sd) * sqrt(0.7)) ## 70% variance to signal
  log_sigma_n <- unname(log(emp_sd * sqrt(0.3))) ## 30% variance to noise
  
  # SD across donors within each bin
  sd_val <- tapply(feature_vec, argo_env$metadata$condition_key, sd, na.rm=T); 
  log_sigma_d <- mean(sd_val, na.rm=T) # mean SD across all age groups
  
  parInt <- c(log_bw, log_sigma_f, log_sigma_d, log_sigma_n)
  tryCatch({
    res <- stats::optim(par = parInt, 
                        fn = nll, 
                        gr = gradients,
                        dist_=argo_env$r_x, 
                        sq_dist_=argo_env$dsqx,
                        y_=feature_vec, 
                        B=argo_env$B,
                        cov_donor=argo_env$cov_donor, 
                        noise_diag=argo_env$noise_diag, 
                        noise_groups=argo_env$noise_groups,
                        obs_idx=argo_env$obs_idx,
                        N=argo_env$N,
                        KERNEL=argo_env$KERNEL, 
                        FIT_RANDOM_INTERCEPT=argo_env$FIT_RANDOM_INTERCEPT,
                        LAMBDA=LAMBDA,
                        method = 'L-BFGS-B', 
                        lower = c(min_log_bw, rep(-3, 2 + max(argo_env$noise_diag))),
                        upper = c(max_log_bw,  rep(3, 2 + max(argo_env$noise_diag))),
                        control = list(maxit = 1000, 
                                       trace = 0,
                                       factr=1e10
                        )
    );
    list(par=res$par, nll=res$value, conv=res$convergence, ok=TRUE)
  }, error=function(e){
    list(par=rep(NA_real_, length(parInt)), nll=NA_real_,conv=-1L, 
         ok=FALSE,err=conditionMessage(e))
  })
  
}

#' run contrast test for given feature
#' 
#' @description
#' We use the specific data generative model and contrast vector to perfom differential
#' test for given feature. 
#' 
#' @param FEATURE feature to test
#' @param kernel_params matrix of fitted kernel parameters
#' @param ccmat design matrix for null hypothesis
#' @param argo_env list of variables for fitting generative model
#' 
run_contrast_test <- function(FEATURE,
                              kernel_params,
                              ccmat,
                              argo_env){
  if(!exists(".cpp_loaded", envir=.GlobalEnv)){
    Rcpp::sourceCpp('src/argo/contrast_test.cpp')
    assign(".cpp_loaded", TRUE, envir=.GlobalEnv)
  }
  if(!(is.character(FEATURE))){
    stop('Type Error: FEATURE must be a string')
  }
  if(is.na(match(FEATURE, colnames(argo_env$counts)))){
    stop('Value Error: FEATURE must be in counts matrix')
  }
  if(is.na(match(FEATURE, rownames(kernel_params)))){
    stop('Value Error: FEATURE must have fitted parameters')
  }
  if(!(is_double(argo_env$CONTRAST_VEC))){
    stop('Type Error: Contrast vector should be numeric')
  }
  if(!(sum(argo_env$CONTRAST_VEC)==0)){
    stop('Value Error: contrast vector should sum to zero')
  }
  tryCatch({
    res <- ARGO_contrast_test(par=kernel_params[FEATURE, ], 
                              y_ = argo_env$counts[, FEATURE],
                              contrast_vec = argo_env$CONTRAST_VEC,
                              dist_x=argo_env$r_x, 
                              dist_tx=argo_env$r_x,
                              sq_dist_x=argo_env$dsqx,
                              sq_dist_tx=argo_env$dsqx,
                              B=argo_env$B,
                              W = argo_env$W,
                              cov_donor=argo_env$cov_donor, 
                              noise_diag=argo_env$noise_diag, 
                              obs_idx=argo_env$obs_idx,
                              cc = ccmat,
                              N=argo_env$N,
                              KERNEL=argo_env$KERNEL, 
                              FIT_RANDOM_INTERCEPT=argo_env$FIT_RANDOM_INTERCEPT);
    list(res=res, ok=TRUE)
  }, error=function(e){
    list(res=list(NA_real_,NA_real_), ok=FALSE, 
         feature=FEATURE,err=conditionMessage(e))
  })
}

#' given the fitted test statistic and covariance kernels, compute analytic p-value
#' and confidence band for gene of interest
analyze_statistics <- function(res){
  if(any(is.na(match(c('test_statistic','cov_statistic'), names(res))))){
    stop('Value Error: res must have both test statistic and covariance matrix')
  }
  if(!exists(".cpp_loaded", envir=.GlobalEnv)){
    Rcpp::sourceCpp('src/argo/contrast_test.cpp')
    assign(".cpp_loaded", TRUE, envir=.GlobalEnv)
  }
  tryCatch({
    neglogp <- compute_analytic_pval(cov_statistic=res[['cov_statistic']],
                                     test_statistic=res[['test_statistic']])
    
    conf_band <- KLT_conf_band_mc(cov_statistic = res$cov_statistic, 
                                  conf_level=0.99)
    list(neglogp=neglogp, CI_band=conf_band, ok=TRUE)
  }, error=function(e){
    list(neglogp=NA_real_, CI_band=NA_real_,ok=FALSE, 
        err=conditionMessage(e))
  }) 
}

#' visualize posterior fits and confidence bands for the specified feature
visualize_fits <- function(FEATURE, KERNEL_PARAMS, TEST_STAT, CONF_BAND, argo_env){
  if(!exists(".cpp_loaded", envir=.GlobalEnv)){
    Rcpp::sourceCpp('src/argo/contrast_test.cpp')
    assign(".cpp_loaded", TRUE, envir=.GlobalEnv)
  }
  if(is.na(match(FEATURE, colnames(argo_env$counts)))){
    stop('Value Error: FEATURE must be in counts matrix')
  }
  if(is.na(match(FEATURE, rownames(KERNEL_PARAMS)))){
    stop('Value Error: FEATURE must have fitted kernel parameters')
  }
  if(is.na(match(FEATURE, rownames(TEST_STAT)))){
    stop('Value Error: FEATURE must have estimated test statistic')
  }
  if(is.na(match(FEATURE, rownames(CONF_BAND)))){
    stop('Value Error: FEATURE must have estimated confidence band')
  }
  tryCatch({
    fit_posterior <- ARGO_gp_posterior(
      par=KERNEL_PARAMS[FEATURE, ], 
      N=argo_env$N,
      dist_x=argo_env$r_x, 
      sq_dist_x=argo_env$dsqx,
      dist_tx=argo_env$r_x,
      sq_dist_tx = argo_env$dsqx,
      y_=argo_env$counts[, FEATURE], 
      B=argo_env$B,
      cov_donor=argo_env$cov_donor, 
      noise_diag=argo_env$noise_diag, 
      obs_idx=argo_env$obs_idx,
      KERNEL=argo_env$KERNEL, 
      FIT_RANDOM_INTERCEPT=argo_env$FIT_RANDOM_INTERCEPT,
      n_donors = argo_env$n_donors,
      obs_donor = argo_env$obs_donor,
      sample_donor = argo_env$sample_donor
    )
    p1 <- plot_posterior(FEATURE,fit_posterior,argo_env)
    p2 <- plot_CI_bands(FEATURE, 
                        TEST_STAT[FEATURE,],
                        conf_band = CONF_BAND[FEATURE, ],
                        argo_env = argo_env)
    list(posterior=p1, conf_band=p2)
  }, error=function(e){
    list(err=conditionMessage(e), ok=FALSE)
  })
}
