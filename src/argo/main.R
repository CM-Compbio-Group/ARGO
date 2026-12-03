source('src/argo/00-load-packages.R')

Rcpp::sourceCpp('src/argo/likelihood_and_gradients.cpp')
Rcpp::sourceCpp('src/argo/contrast_test.cpp')

ad <- anndata::read_h5ad('~/Desktop/objects/integrated_anndata.h5ad')
counts <- as.matrix(ad$layers['counts'])
metadata <-  ad$obs %>% rownames_to_column('cell_id') %>% 
  as_tibble() %>% select(cell_id,  donor_id, 
                         condition = age, 
                         sample_id = batch,
                         pseudotime = binned_isodepth) %>% 
  mutate(condition = factor(condition, levels = c('4wk', '24wk', '90wk')),
         sample_id=paste0('sample_',sample_id),
         donor_id = factor(donor_id, levels = gtools::mixedsort(unique(donor_id))),
         sample_id=factor(sample_id,levels=gtools::mixedsort(unique(sample_id))))
stopifnot('counts ordering does not match with metadata' = all(rownames(counts) == metadata$cell_id))
argo_env <- argo_prepare_data(counts, metadata)

##--------------------------------------------------
##--------------------------------------------------
feature<-'Olig2'
argo_env$feature_vec <- argo_env$counts[, feature] # extract counts data for this feature
argo_env$KERNEL<-'RBF'
argo_env$FIT_DONOR<-TRUE
argo_env$LAMBDA<-1.0
argo_env$M <- argo_env$N

# randomly initialize likelihood parameters 
log_bw <- runif(1, log(.1), log(.5))
# compute empirical variation in expt1 by condition group
emp_sd <- tapply(argo_env$feature_vec, argo_env$metadata$condition, sd, na.rm = T)
log_sigma_f <-  log(mean(emp_sd) * sqrt(0.7)) ## 70% variance to signal
log_sigma_n <- unname(log(emp_sd * sqrt(0.3))) ## 30% variance to noise

sd_val <- tapply(argo_env$feature_vec, argo_env$metadata$condition_key, sd, na.rm=T); # SD across donors within each bin
log_sigma_d <- mean(sd_val, na.rm=T) # mean SD across all age groups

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

obs_donor <- as.integer(factor(argo_env$metadata$donor_id))-1L
sample_donor <- argo_env$metadata %>% 
                dplyr::distinct(sample_id,donor_id) %>%
                pull(donor_id) %>% as.integer()
sample_donor <- sample_donor -1L
n_donors=length(levels(argo_env$metadata$donor_id))

res <- argo_res[['Olig2']]
bench::mark(
  pval_cpp <- compute_analytic_pval(
    cov_statistic = res$cov_statistic,
    test_statistic = res$test_statistic
  ),
  pval_r <- compute_analytical_pvalue(
    sigma_statistic = res$cov_statistic,
    stat = res$test_statistic
    ), min_iterations = 200
)

bench::mark(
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
  ),
  argo_res_r <- contrast_test_with_funGP(param, argo_env),
  min_iterations = 200
)



bench::mark(
  g_r <- get_posterior_predictive(feature = 'Olig2', 
                                  params=param,
                                  argo_env),
  g_cpp <- ARGO_gp_posterior(par =param,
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
  ),
  check = function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-10, check.attributes = FALSE)),
  min_iterations = 200
)

p <- plot_posterior(g_cpp, argo_env)
print(p)

bench::mark(
  g_r <- contrast_test_with_funGP(param, argo_env),
  g_cpp <- ARGO_contrast_test(par = param,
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
                              KERNEL=KERNEL, 
                              FIT_DONOR=FIT_DONOR
  ),
  check = function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-10, check.attributes = FALSE)),
  min_iterations = 20
)


(lb <- bench::mark(
  rcpp = stats::optim(par = parInt, 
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
  min_iterations = 10)
)
  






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

