suppressMessages({
  library(tidyverse)
  library(forcats)
  library(glue)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(extrafont)
  library(patchwork)
  library(circlize)
  library(EnhancedVolcano)
  
  library(bench)
  library(profvis)
  
  library(RColorBrewer)
  library(pheatmap)
  
  Rcpp::sourceCpp('src/argo/likelihood_and_gradients.cpp')
  Rcpp::sourceCpp('src/argo/contrast_test.cpp')
  
  source('src/argo/fit_ARGO.R')
  source('src/R/argo_prepare_data.R')
  source('src/R/r_wrappers.R')
  source('src/R/generate_cc_matrix.R')
  source('src/R/plot_posterior.R')
  source('src/R/plot_conf_bands.R')
  
})