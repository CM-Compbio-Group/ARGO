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
    Rcpp::sourceCpp(here::here('src/argo/likelihood_and_gradients.cpp'))
    Rcpp::sourceCpp(here::here('src/argo/contrast_test.cpp'))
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
                                       trace = 0
                                       # factr=1e10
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
#' @returns list with ARGO test statistic and covariance matrix, level-ALPHA conf 
#'          band and neglogp for the specified contrast test
run_contrast_test <- function(FEATURE,
                              kernel_params,
                              ccmat,
                              argo_env){
  if(!exists(".cpp_loaded", envir=.GlobalEnv)){
    Rcpp::sourceCpp(here::here('src/argo/contrast_test.cpp'))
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
  if(!(is.numeric(argo_env$ALPHA))){
    stop('Type Error: ALPHA must be double')
  }
  if(!(0 < argo_env$ALPHA && argo_env$ALPHA < 1)){
    stop("Value Error: ALPHA must be between zero and one")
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
    
    res$band <- KLT_conf_band_mc(cov_statistic = res$cov_statistic, 
                             conf_level=argo_env$ALPHA)
    res$neglogp <- compute_analytic_pval(cov_statistic=res[['cov_statistic']],
                                    test_statistic=res[['test_statistic']])
    
    c(res, "ok"=TRUE)
  }, error=function(e){
    list(res=list(NA_real_,NA_real_), ok=FALSE, 
         feature=FEATURE,err=conditionMessage(e))
  })
  
}

#' compute summary statistics based on the exceedence of test statistic outside
#' the confidence bands for each gene. 
summarize_argo_excursions <- function(obj){
  s <- obj$test_statistic
  b <- obj$band
  
  pos_roi <- which(s > b)  
  neg_roi <- which(s < -b)
  
  raw_max_pos <- max(s)
  raw_max_neg <- min(s)
  
  sig_pos_peak <- ifelse(any(pos_roi), max(s[pos_roi]), 0)
  sig_neg_peak <- ifelse(any(neg_roi), abs(min(s[neg_roi])), 0)
  
  mean_sig_pos <- ifelse(any(pos_roi), mean(s[pos_roi]), 0)
  mean_sig_neg <- ifelse(any(neg_roi), mean(s[neg_roi]), 0)
  
  net_sign <- ifelse(sig_pos_peak > sig_neg_peak, 1, -1)

  pos_mass <- sum(s[pos_roi])
  neg_mass <- abs(sum(s[neg_roi]))
  
  polarity <- max(pos_mass, neg_mass)/pmax(pos_mass + neg_mass, 1e-8)
  
  tibble(neglogp = obj$neglogp, 
         raw_max_dev = ifelse(any(abs(s) > b), max(abs(s)), 0), 
         max_pos_dev = ifelse(any(pos_roi), max(s[pos_roi]), max(s)),
         max_neg_dev = ifelse(any(neg_roi), min(s[neg_roi]), min(s)),
         pos_mass = pos_mass,
         neg_mass = neg_mass,
         n_pos_bins = length(pos_roi),
         n_neg_bins = length(neg_roi),
         net_sign = net_sign, 
         directed_deviation = ifelse(net_sign > 0, max_pos_dev, max_neg_dev),
         polarity = polarity
    )
}


summary_statistics <- function(res){
  stat <- res[['test_statistic']]
  band <- res[['band']]
  
  ## find max deviation outside the conf bands
  max_dev <- ifelse(any(abs(stat) > band), max(abs(stat)), 0)
  ## compute directional stats 
  poe_up <- mean(stat > band)
  poe_dn <- mean(stat < -band)
  
  dx <- diff(argo_env$coords)
  ## compute area relative to zero
  exc_up <- (pmax(stat - band, 0) > 0)
  stat_exc_up <- ifelse(exc_up > 0 ,stat, 0)
  auec_up <- sum((stat_exc_up[-1] + stat_exc_up[-argo_env$N]) / 2 * dx) # auc with mean b/w adjacent points
  
  exc_dn <- pmax(-stat - band, 0) #flipping the curve
  stat_exc_dn <- ifelse(exc_dn > 0, -stat, 0) # compute absolute area in negative direction
  auec_dn <- sum((stat_exc_dn[-1] + stat_exc_dn[-argo_env$N]) / 2 * dx)
  
  return(c(
    'neglogp'=res$neglogp,
    'max_deviation' = max_dev,
    'poe_up' = poe_up,
    'poe_down' = poe_dn,
    'auec_up' = auec_up,
    'auec_down' = auec_dn))
}


#' visualize posterior fits and confidence bands for the specified feature
visualize_fits <- function(FEATURE, kernel_params, res, argo_env){
  if(!exists(".cpp_loaded", envir=.GlobalEnv)){
    Rcpp::sourceCpp(here::here('src/argo/contrast_test.cpp'))
    assign(".cpp_loaded", TRUE, envir=.GlobalEnv)
  }
  if(is.na(match(FEATURE, colnames(argo_env$counts)))){
    stop('Value Error: FEATURE must be in counts matrix')
  }
  if(is.na(match(FEATURE, rownames(kernel_params)))){
    stop('Value Error: FEATURE must have fitted kernel parameters')
  }
  if(is.na(match(FEATURE, names(res)))){
    stop('Value Error: FEATURE must have testing results')
  }
  
  tryCatch({
    fit_posterior <- ARGO_gp_posterior(
      par=kernel_params[FEATURE, ], 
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
                        res[[FEATURE]]$test_statistic,
                        res[[FEATURE]]$band,
                        argo_env = argo_env)
    list(posterior=p1, conf_band=p2,ok=TRUE)
  }, error=function(e){
    list(err=conditionMessage(e), ok=FALSE)
  })
}

compute_stat_binary <- function(res_argo){
  
  stat_binary <- lapply(res_argo, function(res) {
    stat <- res[['test_statistic']];
    band <- res[['band']];
    case_when(
      stat < -band ~ -1,
      stat > band ~ 1,
      TRUE ~ 0
    )
  })
  
  stat_binary <- do.call('rbind', stat_binary)
  colnames(stat_binary) <- paste0('bin', 1:argo_env$N)
  return(stat_binary)
}

compute_stat_continuous <- function(res_argo){
  stat_lfc <- lapply(res_argo, function(res) {
    stat <- res[['test_statistic']]; 
    band <- res[['band']];
    case_when(
      abs(stat) > band ~ (stat - band),
      TRUE ~ 0
    )
  })
  
  stat_lfc <- do.call('rbind', stat_lfc)
  colnames(stat_lfc) <- paste0('bin', 1:argo_env$N)
  return(stat_lfc)
}