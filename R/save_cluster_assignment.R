save_cluster_assignment <- function(results_condition, expr_raw_names){
  # Create directory for tables
  set_filepath <- file.path("results","cluster_assignment_tables")
  if(!dir.exists(set_filepath)) dir.create(set_filepath, recursive = TRUE)
  
  # Read the annotation set used
  pull_annotation <- readRDS(str_c("data/annotation/annotation_",results_condition$annotation)) %>% unique()
  pull_cluster <- results_condition$clusters[[1]]

  res <- unique(results_condition$condition[[1]]) %>%
    map(\(condition_i){
      pull_cluster %>%
        dplyr::select(gene,contains(condition_i)) %>%
        set_names(nm = c("gene","cluster")) %>%
        set_names(nm = c("gene",str_c(condition_i,"_cluster")))
    }) %>% list_cbind() %>%
    dplyr::select(!"gene...3")
  colnames(res)[1] <- "gene"
  
  # Add information for annotation genes not present in iWAT counts
  ## Or annotation genes removed during cluster refinement
  other_cluster <- pull_annotation[!pull_annotation %in% res$gene]
  other_cluster <- data.frame(gene = other_cluster)
  other_cluster <- other_cluster %>%
    mutate(
      alf_cluster = case_when(
        !gene %in% expr_raw_names ~ "No counts",
        gene %in% expr_raw_names ~ "Removed in filter"
      ),
      tan_cluster = case_when(
        !gene %in% expr_raw_names ~ "No counts",
        gene %in% expr_raw_names ~ "Removed in filter"
      )
    )
  
  res[is.na(res)] <- "Removed in filter"
  res <- rbind(res, other_cluster) %>%
    arrange(gene)
  
  file_cluster <- file.path(set_filepath, str_c(results_condition$annotation,"_cluster_assignment.csv"))
  write_csv(res, file = file_cluster)

    
  # Save the summary of reorganization intersections
  res_intersection <- res %>%
    filter(alf_cluster != "No counts") %>%
    mutate(alf_cluster = str_c("alf_",alf_cluster),
           tan_cluster = str_c("tan_",tan_cluster)) %>%
    pivot_longer(contains("cluster"), values_to = "cluster") %>%
    dplyr::select(!name) %>%
    filter(!str_detect(cluster,"Removed"))
    
  res_intersection <- res_intersection %>%
    group_by(gene) %>%
    summarise(intersection = paste(sort(unique(cluster)), collapse = "&"), .groups = "drop") %>%
    count(intersection) %>%
    mutate(intersection = case_when(!str_detect(intersection,"&") ~ str_c(intersection,"_unique"), .default = intersection))
  
  file_intersection <- file.path(set_filepath, str_c(results_condition$annotation,"_summary_reorganization.csv"))
  write_csv(res_intersection, file = file_intersection)
    
  return(c(file_cluster, file_intersection))
}