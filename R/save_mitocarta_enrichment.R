save_mitocarta_enrichment <- function(results){
  set_filepath <- file.path("results/mitocarta_term_enrichment")
  if(!dir.exists(set_filepath)) dir.create(set_filepath)
  
  combine_res <- results$term_count_results %>%
    list_c() %>%
    mutate(condition = results$condition[[1]])
  
  adjust_filepath <- file.path(set_filepath,str_c(results$condition[[1]],"_",
                                                  "mitocarta_term_count.csv"))
  write_csv(combine_res, adjust_filepath)
  
  return(adjust_filepath)
}