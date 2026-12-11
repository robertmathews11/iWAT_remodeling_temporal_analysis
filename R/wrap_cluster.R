wrap_cluster <- function(results_cluster){

  # Create filepath for isolated plots
  set_filepath <- file.path("images",results_cluster$annotation[[1]],
                            str_c(results_cluster$condition[[1]],"_","cluster_isolated"))
  if(!dir.exists(set_filepath)){dir.create(set_filepath)}
  

  # Pull the colors to add to their clusters
  pull_color <- color_pal %>%
    filter(cluster == results_cluster$cluster_name[[1]])
  
  # Prepare time plot
  res_time_plot <- prepare_time(results_cluster$expr_mean[[1]],
                               input_group = results_cluster$cluster_name[[1]],
                               type_prepare = "mean") %>%
    left_join(pull_color, by = c("group" = "cluster")) %>%
    mutate( # add data for ggplot to use
      condition = results_cluster$condition[[1]],
      linewidth = 2,
      spread_lower = pmax(-1, expression - var),
      spread_upper = pmin(1, expression + var)
    ) %>% # Plot the expression over time
    plot_time(file.path(set_filepath, str_c(results_cluster$cluster_name[[1]],"_expr")))  
  
  res_go <- plot_go_dotplot(results_cluster$go_enrichment[[1]],
                           set_filepath = file.path(set_filepath, str_c(results_cluster$cluster_name[[1]],"_go_enrichment")))
  
  return(c(res_time_plot, res_go))
  }