source('src/argo/00-load-packages.R')
source('src/argo/argo_prepare_data.R')

library(profvis)
library(bench)
library(microbenchmark)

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

feature<-'Olig2'
argo_env$feature_vec <- argo_env$counts[, feature] # extract counts data for this feature
argo_env$FIT_DONOR<-TRUE
argo_env$LAMBDA<-1.0
argo_env$obs_idx <- max.col(argo_env$projection, ties.method='first')
# randomly initialize likelihood parameters 
log_bw <- runif(1, log(.1), log(.5))
# compute empirical variation in expt1 by condition group
emp_sd <- tapply(argo_env$feature_vec, argo_env$metadata$condition, sd, na.rm = T)

log_sigma_f <-  log(mean(emp_sd) * sqrt(0.7)) ## 70% variance to signal
log_sigma_n <- log(emp_sd * sqrt(0.3)) ## 30% variance to noise

sd_val <- tapply(argo_env$feature_vec, argo_env$metadata$condition_key, sd, na.rm=T); # SD across donors within each bin
log_sigma_d <- mean(sd_val, na.rm=T) # mean SD across all age groups

parInt <- c(log_bw, log_sigma_f, log_sigma_d, log_sigma_n)

noise_diag_0 <- argo_env$noise_diag-1L
obs_idx_0 <- argo_env$obs_idx-1L
argo_env$KERNEL <- 'RBF'

(lb <- bench::mark(
  f_a=gradients(par = parInt, dist_ = argo_env$r_x,sq_dist_ = argo_env$dsqx,
          B = argo_env$B,cov_donor = argo_env$cov_donor,
          noise_diag = noise_diag_0,
          obs_idx=obs_idx_0,
          y_ = argo_env$feature_vec, 
          N = argo_env$N,
          KERNEL = argo_env$KERNEL,
          LAMBDA = 1.0,
          FIT_DONOR = TRUE
  ),
  f_b=computeNegLogLikelihoodGradient(parInt, argo_env),
  min_iterations = 200
  )
)


(lb <- bench::mark(
  f_a=nll(par = parInt, dist_ = argo_env$r_x,sq_dist_ = argo_env$dsqx,
      B = argo_env$B,cov_donor = argo_env$cov_donor,
      noise_diag = noise_diag_0,
      obs_idx=obs_idx_0,
      y_ = argo_env$feature_vec, N = argo_env$N,
      KERNEL = argo_env$KERNEL,
      LAMBDA = 1.0,
      FIT_DONOR = TRUE
  ),
  f_b=computeNegLogLikelihood(parInt, argo_env),
  min_iterations = 100
  )
)

plot(lb)

microbenchmark(
  nll(par = parInt, dist_ = argo_env$r_x,sq_dist_ = argo_env$dsqx,
      B = argo_env$B,cov_donor = argo_env$cov_donor,noise_diag = argo_env$noise_diag-1L,
      W=argo_env$W,y_ = argo_env$feature_vec, N = argo_env$N,
      KERNEL = 'RBF',LAMBDA = 1.0,projection = argo_env$projection, FIT_DONOR = TRUE
  ),
  computeNegLogLikelihood(parInt, argo_env),
  times = 10L,
  unit = "us"
)


argo_env$features_to_fit <- sample(ad$var$gene_symbol, size = 20, replace = F)
system.time({
  fit_kernel_params(argo_env)
})



system.time({
  fit_kernel_params(argo_env)
})



# only profile the likelihood function and gradient calls
with(argo_env, {
  ## set variables for fitting covariance kernels
  r_x <- as.matrix(dist(coords));  dsqx <- r_x^2 # pairwise distances for fitting covariance kernels
  M <- N
  test_coords <- coords
  r_t <- r_x; dsqt <- dsqx
  r_tx <- r_x; dsqtx <- dsqx
  KERNEL = 'RBF'
  FIT_DONOR <- TRUE
  FIT_CONDITIONAL_NOISE <- TRUE
  LAMBDA <- 1 # regularization for noise terms in GP fits
  
  feature<-'Olig2'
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
})

lbg <- bench::mark(
  # nll <- computeNegLogLikelihood(argo_env$parInt,argo_env),
  nllG <- computeNegLogLikelihoodGradient(argo_env$parInt,argo_env)
)

profvis(computeNegLogLikelihood(argo_env$parInt,argo_env), interval = .01, rerun = T)
