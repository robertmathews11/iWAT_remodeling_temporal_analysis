wrap_island <- function(results){
  
  # Create file paths based on input data
  set_dir <- file.path("images",results$annotation)
  set_filepath <- str_c(set_dir,"/",
                         results$annotation[[1]],"_",results$condition[[1]])
  
  if(!dir.exists(set_dir)) dir.create(set_dir, recursive = TRUE)
  
  # Pull the useful data from the results
  input_time_data <- results$expr_mean[[1]]
  input_cluster <- results$clusters[[1]]
  
  # Attach colors to their clusters
  pull_color <- color_pal[1:length(unique(input_cluster$cluster)),]
  input_cluster <- input_cluster %>%
    left_join(pull_color, by = "cluster")
  
  # Prepare data for plotting expression over time
  prepare_plot <- input_cluster %>% 
    distinct(cluster, color, fill) %>%
    arrange(cluster) %>%
    pmap_dfr(\(cluster_i, color_i, fill_i){
      cluster_res <- input_time_data %>%
        filter(row.names(.) %in% input_cluster[input_cluster$cluster == cluster_i,]$gene) %>%
        prepare_time(input_group = cluster_i,
                     type_prepare = "mean") %>%
        mutate(
          color = color_i,
          fill = fill_i,
          condition = results$condition[[1]],
          spread_lower = pmax(-1, expression - var),
          spread_upper = pmin(1, expression + var)
        )
      return(cluster_res)
    })

  # Prepare data for heatmaps
  heatmap_data <- prepare_heatmap(results$expr_mean[[1]], input_cluster)

  # Plot the heatmap, dendrogram, and time plot. Return file names
  plot_res <- list(
    plot_time(prepare_plot, str_c(set_filepath,"_expr")),
    plot_heatmap(heatmap_data, str_c(set_filepath,"_mapsquare")),
    plot_dendrogram(heatmap_data, str_c(set_filepath,"_mapdend"))
  ) %>%
    list_c()

  # Return file names for targets to track
  return(plot_res)
}