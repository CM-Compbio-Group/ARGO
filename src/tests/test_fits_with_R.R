system.time({
  feature <- 'Ctps1'
  argo_env$feature_vec <- argo_env$counts[, feature] # extract counts data for this feature
  argo_env$KERNEL<-'RBF'
  argo_env$FIT_DONOR<-T
  argo_env$LAMBDA<-1.0
  argo_env$M <- argo_env$N
  argo_env$CONTRAST_VECTOR <- c(-1,0,1)
  
  ccmat=generate_cc_matrix(argo_env$CONTRAST_VECTOR)
  # randomly initialize likelihood parameters 
  log_bw <- runif(1, log(.1), log(.5))
  # compute empirical variation in expt1 by condition group
  emp_sd <- tapply(argo_env$feature_vec, argo_env$metadata$condition, sd, na.rm = T)
  log_sigma_f <-  log(mean(emp_sd) * sqrt(0.7)) ## 70% variance to signal
  log_sigma_n <- unname(log(emp_sd * sqrt(0.3))) ## 30% variance to noise
  
  sd_val <- tapply(argo_env$feature_vec, argo_env$metadata$condition_key, sd, na.rm=T); # SD across donors within each bin
  log_sigma_d <- log(mean(sd_val, na.rm=T)) # mean SD across all age groups
  
  parInt <- c(log_bw, log_sigma_f, log_sigma_d, log_sigma_n)
  
  min_log_bw <- log(min(dist(argo_env$coords)) * 0.5)
  max_log_bw <- log(3*diff(range(argo_env$coords)))
  
  res <- stats::optim(par = parInt, 
                      fn = computeNegLogLikelihood, 
                      gr = computeNegLogLikelihoodGradient,
                      argo_env = argo_env, # pass the current environment
                      method = 'L-BFGS-B', 
                      lower = c(min_log_bw, rep(-3, 2 + length(log_sigma_n))),
                      upper = c(log(7),  rep(3, 2 + length(log_sigma_n))),
                      control = list(maxit = 1000, 
                                     trace = 0)
  )
  
 
  param <- res$par
  
  y_pred <-   get_posterior_predictive(feature, param, argo_env)
  p <- plot_posterior(feature, y_pred, argo_env)
  print(p)
  
  argo_res <- contrast_test_with_funGP(param, argo_env)
  neglogp_ <- compute_analytical_pvalue(argo_res$cov_statistic, 
                                        stat = argo_res$test_statistic)
  print(glue('analytic neglogp : {neglogp_}'))
  
  conf_band <- KLT_CI_bands(argo_res$cov_statistic)
  p <- plot_CI_bands(feature, 
                     test_stat = argo_res$test_statistic,
                     conf_band = conf_band, 
                     argo_env = argo_env)
  print(p)
  
})
