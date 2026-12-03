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
  
  Rcpp::sourceCpp(here::here('src/argo/likelihood_and_gradients.cpp'))
  Rcpp::sourceCpp(here::here('src/argo/contrast_test.cpp'))
  
  source(here::here('src/argo/prepare_data.R'))
  source(here::here('src/argo/r_wrappers.R'))
  source(here::here('src/argo/generate_cc_matrix.R'))
  source(here::here('src/argo/plot_posterior.R'))
  source(here::here('src/argo/plot_conf_bands.R'))
  
})