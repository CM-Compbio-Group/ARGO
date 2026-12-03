#' prepare binned data for running ARGO
#' 
#' @description
#' build bin-level counts and coordinates from single-cell expression matrix and
#' metadata.
#' 
#' @details
#' This is the first step for running ARGO. The user provides the single cell counts
#' matrix and metadata, as well as number of bins of pseudo-bulk data to output. 
#' The metadata must have columns indicating the spatial/temporal coordinates for 
#' cells, and the covariates for differential testing. The user can optionally
#' include a random intercept to the GP fits. This is useful to accomodate donor-
#' specific shifts without longitudinal data.  
#' 
#' N_BINS needs to be an integer. Please add the "L" suffix when passing argument.
#' If ambient coordinate space is 1D, we tile data into equally populated bins. 
#' If space is high dimensional, we perform k-means clustering of the coordinates
#' after scaling. 
#' 
#' The present implementation assumes a single categorical covariate of interest, 
#' whose levels are mapped to independent latent processes sharing the same covariance
#' structure (the ICM model). Extensions to modeling interactions between covariates
#' will be added in future. 
#' 
#' We assume the data has multiple biological replicates for each condition level,
#' and this identity must be labeled as "sample_id" in the metadata. Cell/spatial
#' barcodes must be encoded in "cell_id" column.
#' 
#' 
#' We marginalize over bins that have high sparsity--with over 20 features unobserved.
#' 
#' @param counts numeric matrix with single cell counts
#' @param metadata cell-level metadata as dataframe 
#' @param N_BINS integer; number of bins to generate pseudo-bulk counts over. 
#'        Must be in range [2, 1000].
#' @param coord_axis vector of strings; metadata columns that indicates the
#'        (multi-dimensional) spatio-temporal coordinates for each cell.  
#' @param covar string that identify covariates used to build
#'        the coregionalization matrix
#' @param intercept_column optional argument to include a random intercept in the
#'        model to accomodate batch / donor level effects with repeated measurements.
#'        
#' @return S3 class object with pseudobulk counts and coregionalization matrices
#'        necessary for fitting the multi-output Gaussian Process model                  
#'        
#'          
argo_prepare_data <- function(counts, metadata, N_BINS=30L, 
                              coord_axis=c('pseudotime'), 
                              covar='condition', 
                              intercept_column='donor_id'
                              ){
  
  ## ensure inputs are valid
  if(!is.integer(N_BINS) || N_BINS < 0){
    stop('Type Error : N_BINS must be positive integer')
  }
  if(N_BINS < 2 || N_BINS > 1000){
    stop('Value Error : number of intervals not in valid range')
  }
  if(!is.numeric(counts)){
    stop('Type Error : counts matrix must be numeric')
  }
  if(!(all(c('cell_id','sample_id', coord_axis, covar, intercept_column) %in% 
           colnames(metadata)))){
    stop('Value Error : metadata must have columns "sample_id", "bin" and "condition')
  }
  stopifnot("counts matrix and metadata must be ordered" = all(rownames(counts) 
                                                               == metadata$cell_id))
  
  stopifnot('Type Error: ambient coordinates must be numeric'=
              metadata %>% select(all_of(coord_axis)) %>% 
              purrr::map_lgl(is.numeric) %>% all()
            )
  stopifnot('Type Error: covariate column must be categorical (factor)'=
              metadata %>% select(all_of(covar)) %>% 
              purrr::map_lgl(is.factor) %>% all()
  )
  
  #=============================================================================
  # check whether ambient space is multi-dimensional and define bins correspondingly
  #=============================================================================
  if(length(coord_axis)==1){
    # get bin identitites by tiling the coordinate axes
    metadata <- metadata %>% 
      mutate(bin = factor(ntile(.data[[coord_axis]], n = N_BINS))) %>% 
      group_by(bin) %>% 
      mutate(coord_1 = mean(.data[[coord_axis]])) %>% 
      ungroup() %>%
      mutate(grid_key = paste(sample_id, bin, sep = '___'), 
             condition_key = paste({{covar}}, bin, sep = '___')) %>%
      mutate(grid_key = factor(grid_key, 
                               levels = gtools::mixedsort(unique(grid_key))),
             condition_key = factor(condition_key, 
                                    levels = gtools::mixedsort(unique(condition_key))))
    
  }else{
    # get bins by k-means clustering
    coords <- metadata %>% select(coord_axis) %>% as.matrix()
    km=kmeans(coords, centers=N_BINS,nstart=25)
    metadata <- metadata %>% 
          mutate(bin=km$cluster) %>% 
          right_join(tibble(bin=1:N_BINS, as_tibble(km$centers, .name_repair=
                      ~paste0('coord_',1:length(coord_axis)))), by='bin')%>%
          mutate(grid_key = paste(sample_id, bin, sep = '___'), 
                 condition_key = paste({{covar}}, bin, sep = '___')) %>%
          mutate(grid_key = factor(grid_key, 
                               levels = gtools::mixedsort(unique(grid_key))),
                  condition_key = factor(condition_key, 
                               levels = gtools::mixedsort(unique(condition_key))))
  }
  
  # prepare the pseudobulk counts data
  bin_cts <- rowsum(counts, group = metadata$grid_key)
  #=============================
  # prepare bin level metadata
  #=============================
  bin_meta <- metadata %>% select(-c(cell_id, domain_annotation, cell_type, pseudotime)) %>% 
    distinct() %>% arrange(grid_key)
  stopifnot('binned counts does not match with metadata' = all(rownames(bin_cts) 
                                                         == bin_meta$grid_key))
  #====================================
  # filter out bins with high sparsity
  #====================================
  bin_meta <- bin_meta %>% 
    mutate(sparsity = rowSums(bin_cts == 0)) %>%
    dplyr::filter(sparsity < 20)
  
  bin_cts <- bin_cts[bin_meta$grid_key, ]
  #========================================================================
  ## build the full unobserved regular spatial grid (n_slides x N)
  #========================================================================
  full_grid <- expand_grid(
    sample_id =  levels(bin_meta$sample_id), ## first argument varies slowest
    bin =  levels(bin_meta$bin)) %>% 
    mutate(grid_key = paste(sample_id, bin, sep = '___'))
  
  ## make the same variable with bin_meta
  bin_meta <- bin_meta %>% 
    arrange(match(grid_key, full_grid$grid_key))
  ## construct the permutation matrix projection_matrix
  matched_indices <- match(bin_meta$grid_key, full_grid$grid_key)
  
  n_obs <- nrow(bin_meta); n_full <- nrow(full_grid)
  projection_matrix <- matrix(0, nrow = n_obs, ncol = n_full)
  for(i in seq_len(n_obs)){
    projection_matrix[i, matched_indices[i]] <- 1
  }
  print(dim(projection_matrix))
  obs_idx <- max.col(projection_matrix, ties.method='first')-1L
  #=========================================
  ## prepare the coregionalization matrix
  #=========================================
  slide_df <- bin_meta %>% 
    distinct(across(all_of(c('sample_id', intercept_column, covar)))) 
  
  W <- model.matrix(~0 + slide_df[[covar]])
  B <- tcrossprod(W) 
  
  noise_diag <- as.numeric(slide_df %>% pull(covar))
  noise_groups=lapply(1:max(noise_diag), function(j) which(rep(noise_diag==j, each=N_BINS))-1L)
  
  ## donor-intercept structure in observed space
  if(!is.null(intercept_column)){
    Z_donor <- model.matrix(~0 + bin_meta[[intercept_column]])
    cov_donor <- tcrossprod(Z_donor)
  }
  
  stopifnot('counts matrix is not aligned with metadata' = all(rownames(bin_cts)
                                                           == bin_meta$grid_key))
  #============================================================
  # normalize and center the counts data
  #============================================================
  suppressWarnings({bin_cts <- scale(t(DESeq2::varianceStabilizingTransformation(t(bin_cts))), 
                   center = T, scale = T)})
  #============================================================
  ## prepare distance matrices for computing covariance kernels
  #============================================================
  coords=bin_meta %>% 
    arrange(bin) %>%
    select(bin, all_of(paste0('coord_',
           seq_along(coord_axis)))) %>%
    distinct() %>% 
    select(-bin) %>%
    as.matrix()
  
  r_x <- as.matrix(dist(coords));  
  dsqx <- r_x^2 # pairwise distances for fitting covariance kernel
  
  #============================================================
  ## return class object with all variables of interest
  #============================================================
  # numeric vectors in object have zero-based indexing for Rcpp backends.
  argo_env <- structure(list(
    counts=bin_cts, 
    metadata=bin_meta,
    coords=coords,
    r_x=r_x,
    dsqx=dsqx,
    N=N_BINS,
    W=W,
    B=B,
    cov_donor=cov_donor,
    noise_diag=noise_diag-1L,
    noise_groups=noise_groups,
    obs_idx=obs_idx,
    n_donors = length(levels(bin_meta$donor_id)),
    obs_donor=as.integer(factor(bin_meta$donor_id))-1L,
    sample_donor=bin_meta %>% 
      dplyr::distinct(sample_id,donor_id) %>%
      pull(donor_id) %>% as.integer()-1L
  ), class = 'ARGO')

  return(argo_env)
}


