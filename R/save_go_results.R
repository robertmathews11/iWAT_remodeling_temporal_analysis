save_go_results <- function(results_cluster){

  set_filepath_count <- file.path("results/go_term_count")
  if(!dir.exists(set_filepath_count)) dir.create(set_filepath_count)

  res <- results_cluster %>%
    dplyr::select(condition, annotation, cluster_name, go_count) %>%
    pmap(\(condition_i, annotation_i, cluster_name_i, go_count_i){
      go_count_i %>%
        mutate(condition = condition_i,
               annotation = annotation_i,
               cluster = cluster_name_i)
      }) %>% list_c()
  
  adjust_filepath_count <- file.path(set_filepath_count, str_c(results_cluster$annotation[1],"_",
                                                               results_cluster$condition[1],"_",
                                                               "go_count.csv"))
  write_csv(res, file = adjust_filepath_count)
  
  set_filepath_enrichment <- "results/go_term_enrichment"
  if(!dir.exists(set_filepath_enrichment)) dir.create(set_filepath_enrichment)
  
  
  res <- results_cluster %>%
    dplyr::select(condition, annotation, cluster_name, go_enrichment) %>%
    pmap(\(condition_i, annotation_i, cluster_name_i, go_enrichment_i){
      go_enrichment_i %>%
        mutate(condition = condition_i,
               annotation = annotation_i,
               cluster = cluster_name_i)
  }) %>% list_c()
  
  adjust_filepath_enrichment <- file.path(set_filepath_enrichment, str_c(results_cluster$annotation[1],"_",
                                                                         results_cluster$condition[1],"_",
                                                                         "go_enrichment.csv"))
  write_csv(res, file = adjust_filepath_enrichment)
  
  return(c(adjust_filepath_count, adjust_filepath_enrichment))
}