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
                      fn = nll, 
                      gr = gradients,
                      dist_=argo_env$r_x, 
                      sq_dist_=argo_env$dsqx,
                      y_=argo_env$feature_vec, 
                      B=argo_env$B,
                      cov_donor=argo_env$cov_donor, 
                      noise_diag=argo_env$noise_diag-1L, 
                      noise_groups=argo_env$noise_groups,
                      obs_idx=argo_env$obs_idx-1L,
                      N=argo_env$N,
                      LAMBDA=argo_env$LAMBDA,
                      KERNEL=argo_env$KERNEL, 
                      FIT_DONOR=argo_env$FIT_DONOR,
                      method = 'L-BFGS-B', 
                      lower = c(min_log_bw, rep(-3, 2 + max(argo_env$noise_diag))),
                      upper = c(log(7),  rep(3, 2 + max(argo_env$noise_diag))),
                      control = list(maxit = 1000, 
                                     trace = 0
                      )
  )
  
  param <- res$par
  
  y_pred <-   ARGO_gp_posterior(par =param,
                                 N=argo_env$N,
                                 rx=argo_env$r_x, 
                                 dsqx=argo_env$dsqx,
                                 rtx=argo_env$r_x,
                                 dsqtx = argo_env$dsqx,
                                 y_=argo_env$feature_vec, 
                                 B=argo_env$B,
                                 cov_donor=argo_env$cov_donor, 
                                 noise_diag=argo_env$noise_diag-1L, 
                                 obs_idx=argo_env$obs_idx-1L,
                                 KERNEL=argo_env$KERNEL, 
                                 FIT_DONOR=argo_env$FIT_DONOR,
                                 n_donors = n_donors,
                                 obs_donor = obs_donor,
                                 sample_donor = sample_donor
  )
  
  p <- plot_posterior(feature, y_pred, argo_env)
  print(p)
  
  argo_res_cpp <- ARGO_contrast_test(par = param,
                                 contrast_vec=argo_env$CONTRAST_VECTOR,
                                 dist_x=argo_env$r_x, 
                                 dist_tx = argo_env$r_x,
                                 sq_dist_x=argo_env$dsqx,
                                 sq_dist_tx =argo_env$dsqx,
                                 y_=argo_env$feature_vec, 
                                 B=argo_env$B,
                                 cov_donor=argo_env$cov_donor, 
                                 noise_diag=argo_env$noise_diag-1L, 
                                 obs_idx=argo_env$obs_idx-1L,
                                 W = argo_env$W,
                                 cc = ccmat,
                                 N=argo_env$N,
                                 KERNEL=argo_env$KERNEL, 
                                 FIT_DONOR=argo_env$FIT_DONOR
  )
  
  neglogp_ <- compute_analytic_pval(argo_res_cpp$cov_statistic, 
                                    test_statistic = argo_res_cpp$test_statistic)
  print(glue('analytic neglogp : {neglogp_}'))
  
  conf_band <- KLT_conf_band_mc(argo_res_cpp$cov_statistic)
  p <- plot_CI_bands(feature, 
                     test_stat = argo_res_cpp$test_statistic,
                     conf_band = conf_band, 
                     argo_env = argo_env)
  print(p)
  
})
