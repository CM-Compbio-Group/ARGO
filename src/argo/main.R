source('src/argo/00-load-packages.R')
source('src/argo/argo_prepare_data.R')

library(bench)

ad <- anndata::read_h5ad('~/Desktop/objects/integrated_anndata.h5ad')
counts <- as.matrix(ad$layers['counts'])
metadata <-  ad$obs %>% rownames_to_column('cell_id') %>% 
  as_tibble() %>% select(cell_id,  donor_id, 
                         condition = age, sample_id = batch,
                         pseudotime = binned_isodepth) %>% 
  mutate(condition = factor(condition, levels = c('4wk', '24wk', '90wk')),
         donor_id = factor(donor_id, levels = gtools::mixedsort(unique(donor_id))))
stopifnot('counts ordering does not match with metadata' = all(rownames(counts) == metadata$cell_id))

argo_env <- argo_prepare_data(counts, metadata)



feature<-'Olig1'
argo_env$feature_vec <- argo_env$counts[, feature] # extract counts data for this feature
argo_env$KERNEL<-'RBF'
argo_env$FIT_DONOR<-TRUE
argo_env$LAMBDA<-1.0

# randomly initialize likelihood parameters 
log_bw <- runif(1, log(.1), log(.5))
# compute empirical variation in expt1 by condition group
emp_sd <- tapply(feature_vec, argo_env$metadata$condition, sd, na.rm = T)
log_sigma_f <-  log(mean(emp_sd) * sqrt(0.7)) ## 70% variance to signal
log_sigma_n <- log(emp_sd * sqrt(0.3)) ## 30% variance to noise

sd_val <- tapply(feature_vec, argo_env$metadata$condition_key, sd, na.rm=T); # SD across donors within each bin
log_sigma_d <- mean(sd_val, na.rm=T) # mean SD across all age groups

parInt <- c(log_bw, log_sigma_f, log_sigma_d, log_sigma_n)

(lb <- bench::mark(
  rcpp = stats::optim(par = parInt, 
                      fn = nll, 
                      gr = gradients,
                      dist_=argo_env$r_x, 
                      sq_dist_=argo_env$dsqx,
                      y_=feature_vec, 
                      B=argo_env$B,
                      cov_donor=argo_env$cov_donor, 
                      noise_diag=argo_env$noise_diag-1L, 
                      noise_groups=argo_env$noise_groups,
                      obs_idx=argo_env$obs_idx,
                      N=argo_env$N,
                      LAMBDA=LAMBDA,
                      KERNEL=KERNEL, 
                      FIT_DONOR=FIT_DONOR,
                      method = 'L-BFGS-B', 
                      lower = c(min_log_bw, rep(-3, 2 + max(argo_env$noise_diag))),
                      upper = c(log(7),  rep(3, 2 + max(argo_env$noise_diag))),
                      control = list(maxit = 1000, 
                                     trace = 0,
                                     factr=1e10)
  ),
  r=stats::optim(par = parInt, 
               fn = computeNegLogLikelihood,
               gr = computeNegLogLikelihoodGradient,
               argo_env=argo_env,
               method = 'L-BFGS-B',
               lower = c(min_log_bw, rep(-3, 2 + max(argo_env$noise_diag))),
               upper = c(log(7),  rep(3, 2 + max(argo_env$noise_diag))),
               control = list(maxit = 1000,
                              trace = 0,
                              factr=1e10)
  ),
  min_iterations = 5)
)
  


min_bw <- min(dist(argo_env$coords)) * 0.5
min_log_bw <- log(min_bw)
max_bw <- 3*diff(range(argo_env$coords))
max_log_bw <- log(max_bw)



(lb <- bench::mark(
  rcpp = stats::optim(par = parInt, 
                             fn = nll, 
                             gr = gradients,
                             dist_=argo_env$r_x, sq_dist_=argo_env$dsqx,
                             y_=argo_env$feature_vec, B=argo_env$B,
                             cov_donor=argo_env$cov_donor, 
                             noise_diag=argo_env$noise_diag-1L, 
                             noise_groups=noise_groups,
                             obs_idx=argo_env$obs_idx-1L,
                             N=argo_env$N, LAMBDA=argo_env$LAMBDA,
                             KERNEL=argo_env$KERNEL, 
                             FIT_DONOR=argo_env$FIT_DONOR,
                             method = 'L-BFGS-B', 
                             lower = c(min_log_bw, rep(-3, 2 + max(argo_env$noise_diag))),
                             upper = c(log(7),  rep(3, 2 + max(argo_env$noise_diag))),
                             control = list(maxit = 1000, 
                                            trace = 0,
                                            factr=1e10)
  ),
  # r=stats::optim(par = parInt, 
  #                fn = computeNegLogLikelihood, 
  #                gr = computeNegLogLikelihoodGradient,
  #                argo_env=argo_env,
  #                method = 'L-BFGS-B', 
  #                lower = c(min_log_bw, rep(-3, 2 + max(argo_env$noise_diag))),
  #                upper = c(log(7),  rep(3, 2 + max(argo_env$noise_diag))),
  #                control = list(maxit = 1000, 
  #                               trace = 0)
  # ),
  min_iterations = 20
  )
)

