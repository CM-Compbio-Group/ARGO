fit_kernel_params <- function(data_env){
  with(data_env, {
    ## set variables for fitting covariance kernels
    r_x <- as.matrix(dist(coords));  dsqx <- r_x^2 # pairwise distances for fitting covariance kernels
    M <- N
    test_coords <- coords
    r_t <- r_x; dsqt <- dsqx
    r_tx <- r_x; dsqtx <- dsqx
  
    # only fit likelihood model when parameters are not available
    #--------------------------------
    ## set constraints for kernel bandwidth
    #--------------------------------
    min_bw <- min(dist(coords)) * 0.5
    min_log_bw <- log(min_bw)
    max_bw <- 3*diff(range(coords))
    max_log_bw <- log(max_bw)
    n_noise <- length(unique(noise_diag)) # number of noise parameters to fit
    
    #===================================================================
    ## fitting variables
    #===================================================================
    KERNEL = 'RBF'
    FIT_DONOR <- TRUE
    FIT_CONDITIONAL_NOISE <- TRUE
    LAMBDA <- 1 # regularization for noise terms in GP fits
    
    #===================================================================
    ## parameter estimation for each feature
    #===================================================================
    kernel_params <- vector('list', length = length(features_to_fit))
    
    for(feature in features_to_fit){
      feature_vec <- counts[, feature] # extract counts data for this feature
      
      # randomly initialize likelihood parameters 
      log_bw <- runif(1, log(.1), log(.5))
      # compute empirical variation in expt1 by condition group
      emp_sd <- tapply(feature_vec, metadata$condition, sd, na.rm = T)
      
      log_sigma_f <-  log(mean(emp_sd) * sqrt(0.7)) ## 70% variance to signal
      log_sigma_n <- log(emp_sd * sqrt(0.3)) ## 30% variance to noise
      
      sd_val <- tapply(feature_vec, metadata$condition_key, sd, na.rm=T); # SD across donors within each bin
      log_sigma_d <- mean(sd_val, na.rm=T) # mean SD across all age groups
      
      parInt <- c(log_bw, log_sigma_f, log_sigma_d, log_sigma_n)
      
      optimResult = optim(par = parInt, 
                                 fn = computeNegLogLikelihood, 
                                 gr = computeNegLogLikelihoodGradient,
                                 argo_env = data_env, # pass the current environment
                                 method = 'L-BFGS-B', 
                                 lower = c(min_log_bw, rep(-3, 2 + n_noise)),
                                 upper = c(log(7),  rep(3, 2 + n_noise)),
                                 control = list(maxit = 1000, 
                                                trace = 0)
      )
      
      kernel_params[[feature]] <- c(bandwidth = exp(optimResult$par[1]), 
                                    sigma_f = exp(optimResult$par[2]), 
                                    sigma_d = exp(optimResult$par[3]), 
                                    sigma_n = exp(optimResult$par[4:(4 + n_noise - 1)]))
      
        
    }
    
    kernel_params <- do.call('rbind', kernel_params)
    colnames(kernel_params) <- c('bandwidth', 'sigma_f','sigma_d', paste('sigma_n', 1:n_noise, sep = ''))
    return(kernel_params)
  })
}
