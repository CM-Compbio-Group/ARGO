fit_gene <- function(feature,argo_env, KERNEL, LAMBDA, FIT_DONOR, 
                     min_log_bw,max_log_bw){
  
  if(!exists(".cpp_loaded", envir=.GlobalEnv)){
    Rcpp::sourceCpp('src/argo/likelihood_and_gradients.cpp')
    assign(".cpp_loaded", TRUE, envir=.GlobalEnv)
  }
 
  
  feature_vec <- argo_env$counts[, feature]
  # randomly initialize likelihood parameters 
  log_bw <- runif(1, log(.1), log(.5))
  # compute empirical variation in expt1 by condition group
  emp_sd <- tapply(feature_vec, argo_env$metadata$condition, sd, na.rm = T)
  log_sigma_f <-  log(mean(emp_sd) * sqrt(0.7)) ## 70% variance to signal
  log_sigma_n <- unname(log(emp_sd * sqrt(0.3))) ## 30% variance to noise
  
  sd_val <- tapply(feature_vec, argo_env$metadata$condition_key, sd, na.rm=T); # SD across donors within each bin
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
                        noise_diag=argo_env$noise_diag-1L, 
                        noise_groups=argo_env$noise_groups,
                        obs_idx=argo_env$obs_idx,
                        N=argo_env$N,
                        KERNEL=KERNEL, 
                        LAMBDA=LAMBDA,
                        FIT_DONOR=FIT_DONOR,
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
  
library(futurize)
library(future.apply)
plan(multisession, workers=12L)

min_log_bw <- log(min(dist(argo_env$coords)) * 0.5)
max_log_bw <- log(3*diff(range(argo_env$coords)))

# bench::mark(
  fits <- future_lapply(
    ad$var_names, 
    FUN = fit_gene,
    argo_env=argo_env, 
    KERNEL='RBF', LAMBDA=1.0, FIT_DONOR=TRUE, 
    min_log_bw=min_log_bw,
    max_log_bw=log(7.0),
    future.seed=TRUE
  )
  # , min_iterations = 1
# )

par_est <- do.call(rbind, lapply(fits, `[[`, "par"))
nll_est <- vapply(fits, `[[`, numeric(1), "nll")
conv    <- vapply(fits, `[[`, integer(1), "conv")
sum(conv)


kernel_params<- do.call(rbind, lapply(fits, `[[`, 'par'))
rownames(kernel_params) <- ad$var_names
colnames(kernel_params) <- c('bw','sigma_f','sigma_d','sigma_n1','sigma_n2','sigma_n3')
pheatmap(kernel_params)

argo_env$kernel_params <- exp(kernel_params)
argo_env$CONTRAST_VECTOR <- c(-1,0,1)
argo_env$M <- argo_env$N

argo_env$KERNEL <- 'RBF'
argo_env$FIT_DONOR<-TRUE

y_pred <- get_posterior_predictive('Olig2', argo_env)
p <- plot_posterior(y_pred,'Olig2', argo_env)
print(p)

ccmat <- generate_cc_matrix(argo_env$CONTRAST_VECTOR)

bench::mark(
  g_r <- contrast_test_with_funGP(feature = 'Olig2', argo_env),
  g_cpp <- ARGO_contrast_test(par = kernel_params['Olig2', ],
                              contrast_vec=argo_env$CONTRAST_VECTOR,
                              dist_=argo_env$r_x, 
                              sq_dist_=argo_env$dsqx,
                              y_=argo_env$counts[, 'Olig2'], 
                              B=argo_env$B,
                              cov_donor=argo_env$cov_donor, 
                              noise_diag=argo_env$noise_diag-1L, 
                              obs_idx=argo_env$obs_idx,
                              W = argo_env$W,
                              cc = ccmat,
                              N=argo_env$N,
                              KERNEL=KERNEL, 
                              FIT_DONOR=FIT_DONOR
                            ),
  check = function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-10, check.attributes = FALSE)),
  min_iterations = 20
)

bench::mark(
  f_r=compute_analytical_pvalue(g_r$cov_statistic,
                                g_r$test_statistic),
  f_cpp=compute_analytic_pval(g_cpp$cov_statistic,
                              g_cpp$test_statistic),
  min_iterations=200
)


bench::mark(
  # f_r=KLT_CI_bands(g_r$cov_statistic, n_samples = 1e3),
  f_cpp=KLT_conf_band_mc(g_cpp$cov_statistic),
  min_iterations=200
)

plot(1:N, f_cpp, ylim=range(c(f_r,f_cpp)),col='red3')
points(1:N,f_r,col='blue3')
legend('topright',bty='n', col=c('red3','blue3'),
       legend=c('band_cpp','band_r'),pch=20)

plan(sequential)


