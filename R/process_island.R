process_island <- function(decisions, expr_raw, pull_res){

  # Min/Max normalization from VST counts
  mean_expr <- normalize_raw(expr_raw, decisions$condition, input_filter = pull_res$gene)
  
  # Turn tiABBA results into data.frame of cluster assignments
  pull_res <- pull_res[match(row.names(mean_expr), pull_res$gene),] %>%
    remove_rownames()
  
  # Correct cluster names to reflect figures
  res_dist <- as.dist(1 - cor(t(mean_expr), method = "pearson"))
  res_hclust <- hclust(res_dist, method = "complete")
  res_order <- res_hclust$labels[res_hclust$order]
  res_clusters <- data.frame(
    gene = res_order
  ) %>%
    left_join(y = pull_res, by = "gene")%>%
    na.omit() %>%
    dplyr::select(cluster) %>%
    unique()
  res_clusters <- if(decisions$condition == "alf"){
    data.frame(
      res_clusters,
      cluster_corrected = str_c("cluster_",seq_len(nrow(res_clusters)))
    )
  } else {
    data.frame(
      rev(res_clusters),
      cluster_corrected = str_c("cluster_",seq_len(nrow(res_clusters)))
    )
  }

  pull_res_corrected <- pull_res %>%
    left_join(res_clusters, by = "cluster") %>%
    dplyr::select(gene, cluster_corrected) %>%
    rename(cluster = cluster_corrected)
  
  # Attach character vector of annotation group names present in iWAT counts
  pull_annotation <- readRDS(str_c("data/annotation/annotation_",decisions$annotation))
  pull_annotation <- pull_annotation[pull_annotation %in% row.names(expr_raw)]
  
  # Return a flat tibble
  res <- tibble(
    condition = decisions$condition,
    annotation = decisions$annotation,
    expr_mean = list(mean_expr),
    clusters = list(pull_res_corrected),
    total_annotation = list(pull_annotation)
  )
  return(res)
}