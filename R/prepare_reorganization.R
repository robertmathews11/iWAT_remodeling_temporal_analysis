prepare_reorganization <- function(input_cluster, input_expr){
  res_map <- prepare_heatmap(input_expr, input_cluster)
  
  cluster_order <- res_map$hclust$labels[res_map$hclust$order]
  cluster_i_ordered <- data.frame(
    gene = cluster_order
  ) %>%
    left_join(y = input_cluster, by = "gene") %>%
    na.omit()
  
  return(cluster_i_ordered)
}
