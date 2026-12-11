wrap_motif <- function(results_motif_enrichment){
  set_filepath <- file.path("images/motif_carriers")
  if(!dir.exists(set_filepath)) dir.create(set_filepath, recursive = TRUE)
  
  # Adjust the characters to make the plot look cleaner
  plot_input <- results_motif_enrichment %>%
    mutate(set_facet = case_when(
      str_detect(intersection,"alf_cluster_1") ~ "ALF 1",
      str_detect(intersection,"alf_cluster_2") ~ "ALF 2",
      .default = "TAN")) %>%
    mutate(motif = str_replace(motif, "\\(", " \\(")) %>%
    mutate(intersection = str_replace_all(intersection,"_cluster_", "  ")) %>%
    mutate(intersection = str_replace(intersection,"alf","ALF")) %>%
    mutate(intersection = str_replace(intersection,"tan","TAN")) %>%
    mutate(intersection = str_replace(intersection,"unique.", "Unique  ")) %>%
    mutate(intersection = str_replace(intersection,"ALF  1.unique","Unique  ALF  1")) %>%
    mutate(intersection = str_replace(intersection,"ALF  2.unique","Unique  ALF  2")) %>%
    mutate(intersection = str_replace(intersection,"\\.", "  U  "))
  
  # Make the plot
  p1 <- plot_input %>%
    ggplot(aes(x = intersection, y = motif, fill = z_scaled, group = set_facet)) +
    geom_tile() +
    geom_text(aes(label = z_scaled), size = 4) +
    facet_wrap(~set_facet, nrow = 1, scales = "free_x") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
    labs(fill = "z Enriched") +
    theme_adobe() +
    theme(text = element_text(family = "Myriad Pro", face = "plain",color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = rel(1.4), color = "black"),
          axis.text.y = element_text(size = rel(1.4), color = "black"),
          axis.title = element_blank(),
          panel.background = element_blank(),
          panel.border = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(size = rel(1.3), color = "black"),
          legend.title = element_text(hjust = 0.5, color = "black"),
          panel.grid = element_blank(),
          panel.grid.major = element_blank())
  
  file_intersection <- file.path(set_filepath, "motif_intersection.pdf")
  pdf(file_intersection, width = 12, height = 9)
  invisible(print(p1))
  dev.off()
  
  ## Take correlation of the z-scores

  matrix_motif <- results_motif_enrichment %>%
    mutate(intersection = str_replace(intersection,"\\.","_")) %>%
    select(intersection, z, quadrant, motif) %>%
    pivot_wider(names_from = intersection, values_from = z) %>%
    mutate(motif = str_replace(motif, "\\(", " \\(")) %>%
    column_to_rownames(var = "motif")
  cor_motif <- cor(t(matrix_motif %>% select(!quadrant)), method = "pearson")
  hclust_motif <- hclust(as.dist(1 - cor_motif), method = "complete")
  
  annotate_motif <- data.frame(
    Quadrant = matrix_motif$quadrant,
    row.names = rownames(matrix_motif)
  )
  
  p2 <- pheatmap(
    cor_motif,
    color = colorRampPalette(c("navy", "white", "red"))(100),
    breaks = seq(-1, 1, length.out = 101),
    cluster_rows = hclust_motif,
    cluster_cols = hclust_motif,
    annotation_col = annotate_motif,
    annotation_names_col = FALSE,
    treeheight_row = 0,
    treeheight_col = 30,
    annotation_legend = TRUE,
    show_colnames = FALSE,
    show_rownames = TRUE,
    legend = T
  )
  
  file_trajectory <- file.path(set_filepath, "motif_trajectory.pdf")
  pdf(file_trajectory, width = 9, height = 5.5, bg = "transparent")
  invisible(print(p2))
  dev.off()
  
  return(c(file_intersection, file_trajectory))
}