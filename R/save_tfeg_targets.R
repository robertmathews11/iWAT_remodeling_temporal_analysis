save_tfeg_targets <- function(results_tfeg_targets){
  
  set_filepath <- file.path("results/tfeg_targets")
  if(!dir.exists(set_filepath)) dir.create(set_filepath, recursive = TRUE)
  
  
  res <- results_tfeg_targets$perm_stats %>%
    list_c() %>%
    rename(tfeg_cluster = cluster, tfeg = tf, target = gene) %>%
    dplyr::select(tfeg, target, tfeg_cluster, condition, p_value, observed_cor, null_mean, null_sd, null_iqr, null_median)
  
  dorothea_confidence <- dorothea::dorothea_mm
  
  res <- res %>%
    left_join(y = dorothea_confidence, by = c("tfeg" = "tf", "target" = "target"))
  
  adjust_filepath <- file.path(set_filepath, str_c(res$condition[1],"_tfeg_targets.csv"))
  write_csv(res, adjust_filepath)
  
  return(adjust_filepath)
}