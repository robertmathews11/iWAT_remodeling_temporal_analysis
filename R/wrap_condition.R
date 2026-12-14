wrap_condition <- function(input_condition){
  
  # Subdirectory for comparison plots
  set_filepath <- file.path("images",input_condition$annotation[[1]],"cross_compare")
  if(!dir.exists(set_filepath)) dir.create(set_filepath, recursive = TRUE)
  
  # Attach colors to their clusters
  prepare_colors <- input_condition$condition[[1]] %>%
    map(\(condition_i){
      pull_annotation <- input_condition$clusters[[1]] %>%
        na.omit() %>%
        dplyr::select(contains(condition_i)) %>%
        unique()
      colnames(pull_annotation) <- "cluster"
      
      pull_color <- color_pal[1:length(unique(pull_annotation$cluster)),]
      pull_annotation <- pull_annotation %>%
        left_join(pull_color, by = "cluster") %>%
        dplyr::select(cluster, color) %>%
        mutate(cluster = str_c(condition_i,"_",cluster))

    }) %>% list_c()
  
  # Prefix condition to cluster assignment
  input_clusters <- input_condition$clusters[[1]] %>%
    mutate(
      alf_cluster = str_c("alf_",alf_cluster),
      tan_cluster = str_c("tan_",tan_cluster)
    )
  
  # Prepare data for sankey plot
  prepare_sankey <- input_clusters %>%
    make_long(alf_cluster, tan_cluster)
  prepare_sankey <- prepare_sankey[!is.na(prepare_sankey$node),]
  
  # Create vector of color-cluster assignments
  color_vec <- setNames(prepare_colors$color, prepare_colors$cluster)
  
  # Match sankey plot order to heatmap order
  # Using order of clusters, determined by hierarchical clustering
  cluster_order <- input_clusters %>%
    pivot_longer(cols = contains("cluster"), values_to = "cluster") %>%
    dplyr::select(cluster) %>%
    deframe() %>%
    unique() %>%
    sort()
  
  # Plot sankey for summary redistribution
  
  res_sankey <- plot_sankey(
    prepare_sankey, color_vec, cluster_order,
    file.path(set_filepath, "sankey_plot")
  )
  
  # Prepare data for redistribution trace plot
  prep_redistribution <- input_condition$condition[[1]] %>%
    map(\(condition_i){
      pull_cluster <- input_clusters %>%
        dplyr::select(gene,contains(condition_i)) %>%
        na.omit() %>%
        set_colnames(value = c("gene","cluster")) %>%
        left_join(prepare_colors, by = "cluster")
      pull_expr <- input_condition$expression[[1]] %>%
        filter(condition == condition_i) %>%
        column_to_rownames(var = "gene") %>%
        dplyr::select(contains("zt"))
      prepare_reorganization(pull_cluster, pull_expr)
    }) %>% set_names(nm = input_condition$condition[[1]])
  
  # Plot redistribution trace
  # reversed order provided for correct alignment to heatmaps in figure
  res_org <- plot_reorganization(prep_redistribution[["alf"]],
                                 prep_redistribution[["tan"]],
                                 reverse_order = F,
                                 file.path(set_filepath,"reorganization_fwd"))
  res_org_rev <- plot_reorganization(prep_redistribution[["alf"]],
                                 prep_redistribution[["tan"]],
                                 reverse_order = T,
                                 file.path(set_filepath,"reorganization_rev"))
  
  res <- c(
    res_sankey,
    res_org,
    res_org_rev
  )
  return(res)
}