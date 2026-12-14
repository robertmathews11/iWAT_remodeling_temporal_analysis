prepare_heatmap <- function(input_time_data, input_cluster){
  
  # Calculate dist, hclust
  cor_expr <- cor(t(input_time_data), method = "pearson")
  hclust_expr <- hclust(as.dist(1 - cor_expr), method = "complete")
  
  # Assign colors
  annotation_names <- input_cluster %>%
    dplyr::select(gene, cluster) %>%
    column_to_rownames(var = "gene")
  annotation_colors <- input_cluster %>%
    distinct(cluster, color) %>%
    arrange(cluster)
  
  annotation_colors <- list(
    cluster = setNames(annotation_colors$color, annotation_colors$cluster)
  )
  
  # Append into input list
  res_list <- list(
    cor = cor_expr,
    hclust = hclust_expr,
    annotation = annotation_names,
    color = annotation_colors
  )
  return(res_list)
  
}