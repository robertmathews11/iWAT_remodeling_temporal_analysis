save_representatives <- function(results){
  set_filepath <- file.path("results/cluster_representatives")
  if(!dir.exists(set_filepath)) dir.create(set_filepath)
  
  combine_res <- results$ranked_representatives %>%
    list_c() %>%
    group_by(cluster_condition) %>%
    slice_max(rank_sum, n = 10) %>%
    ungroup()
  
  adjust_filepath <- file.path(set_filepath,str_c(results$annotation[[1]],"_",
                                                  "cluster_representatives.csv"))
  write_csv(combine_res, adjust_filepath)
  
  return(adjust_filepath)
}