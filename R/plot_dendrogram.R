plot_dendrogram <- function(heatmap_data, input_filepath){
  
  # Convert to dendrogram object
  dend <- as.dendrogram(heatmap_data[["hclust"]])
  
  # Reorder cluster labels to match dendrogram leaf order
  leaf_order <- order.dendrogram(dend)
  
  clusters <- heatmap_data[["annotation"]] %>%
    deframe() %>%
    str_split_i(., "_", 2) %>%
    setNames(rownames(heatmap_data[["annotation"]]))
  
  clusters_ordered <- clusters[labels(dend)]
  
  # Set colors, assign to dendrogram
  color_vec <- heatmap_data[["color"]][["cluster"]] %>%
    setNames(., seq(1:length(.)))
  color_vec <- color_vec[unique(clusters_ordered)]
  
  dend <- dend %>%
    color_branches(clusters = clusters_ordered, col = color_vec)
  
  p1 <- ggplot(dend) +
    labs(title = input_filepath) +
    theme(
      panel.background = element_rect(fill='transparent'),
      plot.background = element_rect(fill='transparent', color=NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.background = element_rect(fill='transparent'),
      legend.box.background = element_rect(fill='transparent')
    )
  
  adjust_filepath <- str_c(input_filepath,".pdf")
  pdf(adjust_filepath, width = 4, height = 2, bg = "transparent")
  invisible(print(p1))
  dev.off()
  return(adjust_filepath)
}