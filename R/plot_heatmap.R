plot_heatmap <- function(heatmap_data, input_filepath){
  # Make and save the plot
  p1 <- pheatmap(
    heatmap_data[["cor"]],
    color = colorRampPalette(c("navy", "white", "red"))(100),
    breaks = seq(-1,1, length.out=(100 + 1)),
    cluster_rows = heatmap_data[["hclust"]],
    cluster_cols = heatmap_data[["hclust"]],
    annotation_col = heatmap_data[["annotation"]],
    annotation_colors = heatmap_data[["color"]],
    annotation_names_col = F,
    annotation_legend = F,
    treeheight_row = 0,
    treeheight_col = 0,
    show_colnames = F,
    show_rownames = F,
    border_color = NA,
    legend = F,
    silent = TRUE
  )
  
  adjust_filepath <- str_c(input_filepath,".png")
  png(adjust_filepath,
      width = 2400, height = 2574, res = 900, bg = "transparent")
  invisible(print(p1))
  dev.off()
  return(adjust_filepath)
}
