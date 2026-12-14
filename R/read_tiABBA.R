read_tiABBA <- function(decisions){
  # Use decisions to read the results file from tiABBA

  decisions_file <- file.path("app/data", str_c(decisions$annotation, "_", decisions$condition), "results")
  pull_res <- readRDS(decisions_file)
  
  # Use tiABBA results to create cluster + gene labels
  pull_res <- pull_res[[as.character(decisions$cor)]][[as.character(decisions$sil)]][["labels"]] %>%
    dplyr::select(decisions$label)
  colnames(pull_res) <- "cluster"
  pull_res <- pull_res %>%
    mutate(cluster = str_c("cluster_",cluster)) %>%
    rownames_to_column(var = "gene")
  
  return(pull_res)
}