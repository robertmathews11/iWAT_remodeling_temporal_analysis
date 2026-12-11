wrap_tfeg_targets <- function(results_tfeg_targets){
  
  set_filepath <- file.path("images/tfeg_targets")
  if(!dir.exists(set_filepath)){dir.create(set_filepath)}
  
  
  res <- plot_go_dotplot(results_tfeg_targets$go_enrichment[[1]],
                         file.path(set_filepath,str_c(results_tfeg_targets$condition[[1]],"_",
                                                      results_tfeg_targets$cluster_name[[1]],"_",
                                                      "enrichment")))
  
  return(res)
}