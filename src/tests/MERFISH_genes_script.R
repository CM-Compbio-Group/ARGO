#' modeling gene expression data along isodepth in MERFISH mouse brain aging study


source('src/argo/00-load-packages.R')
library(future.apply)
n_workers=availableCores() - 4L
plan(multisession, workers=n_workers)
#============================================================
# read anndata with counts and metadata
#============================================================
ad <- anndata::read_h5ad('data/raw/integrated_anndata.h5ad')
counts <- as.matrix(ad$layers['counts'])
metadata <-  ad$obs %>% 
            rownames_to_column('cell_id') %>% 
            as_tibble() %>% 
            select(cell_id,  donor_id, 
                         condition = age, 
                         sample_id = batch,
                         pseudotime = binned_isodepth)  %>% 
           mutate(condition = factor(condition, levels = c('4wk', '24wk', '90wk')),
             sample_id=paste0('sample_',sample_id),
             donor_id = factor(donor_id, levels = gtools::mixedsort(unique(donor_id))),
             sample_id=factor(sample_id,levels=gtools::mixedsort(unique(sample_id))))
stopifnot('counts ordering does not match with metadata' = all(rownames(counts) == metadata$cell_id))
argo_env <- argo_prepare_data(counts, metadata)

#============================================================
## set parameters for analysis
#============================================================
features_to_fit <- ad$var$gene_symbol
## user sets parameters for fitting the GP likelihood model
argo_env$KERNEL <- 'RBF' # one of 'RBF' ,'Matern3' or 'Matern5'
argo_env$FIT_RANDOM_INTERCEPT <- TRUE #whether to include a donor-specific random intercept
argo_env$CONTRAST_VEC <- c(0, -1, 1) # what contrast to fit to data
# confidence band level

#============================================================
# we now loop through and fit gp parameters for all genes in parallel
#============================================================
system.time({
  fits <- future_lapply(
    features_to_fit, 
    FUN = fit_gp_param,
    argo_env=argo_env, 
    future.seed=TRUE
  )
})

# check if there are any problems in convergence
sum(vapply(fits, `[[`, integer(1), "ok")) # all genes pass 

# extract fitted parameters
kernel_params<- do.call(rbind, lapply(fits, `[[`, 'par'))
rownames(kernel_params) <- ad$var_names
colnames(kernel_params) <- c('bw','sigma_f','sigma_d','sigma_n1','sigma_n2','sigma_n3')

#============================================================
# next we will perform the contrast test between conditions of interest and extract
# test statistic and it's covariance
#============================================================
system.time({
  ccmat<-generate_cc_matrix(argo_env$CONTRAST_VEC)
  argo_res <- future_lapply(
    features_to_fit,
    FUN = run_contrast_test,
    kernel_params=kernel_params, 
    ccmat=ccmat, 
    argo_env=argo_env,
    future.seed=TRUE
  )
})

# check if there are any problems in convergence
sum(vapply(argo_res, `[[`, integer(1), "ok")) # all genes pass
# extract the results

## print out a couple of lines for results
argo_res <- lapply(argo_res, '[[', 'res'); 
names(argo_res) <- features_to_fit

#============================================================
## now we can use the learned covariance matrix to learn the analytic pval and 
## confidence bands for every gene
#============================================================
system.time({
  stats <- future_lapply(
    argo_res,
    FUN=analyze_statistics,
    future.seed=TRUE
  )
})

sum(vapply(stats, `[[`, integer(1), "ok")) # all genes pass
# extract neglogp values and conf bands
argo_test_stat <- do.call(rbind, lapply(argo_res, '[[', 'test_statistic'))
neglogp <- vapply(stats, '[[', numeric(1), "neglogp")
ci_band <- do.call(rbind, lapply(stats, '[[', 'CI_band'))

#============================================================
# we can now get posterior fits for features of interest and visualize their
# curves and statistics
#============================================================
features_to_plot <- c(head(names(sort(neglogp, decreasing = T))))

system.time({
  figs <- future_lapply(
    features_to_plot,
    FUN=visualize_fits,
    kernel_params,
    argo_test_stat,
    ci_band,
    argo_env,
    future.seed=TRUE
  )
})

wrap_plots(unlist(figs, recursive=FALSE), ncol=2)

plan(sequential)
