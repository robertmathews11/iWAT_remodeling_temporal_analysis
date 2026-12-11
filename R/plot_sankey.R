# Sankey
plot_sankey <- function(sankey_df, color_vec, input_order, set_filepath) {
  
  set_labels <- sankey_df %>%
    count(node)
  
  colnames(set_labels)[2] <- "label"
  
  p1 <- sankey_df %>%
    arrange(match(node, input_order)) %>%
    left_join(y = set_labels, by = "node") %>%
    ggplot(aes(x = x, next_x = next_x, node = factor(node, levels = rev(input_order)), next_node = next_node,
               fill = factor(node), label = label)) +
    geom_alluvial(flow.alpha = 0.6, width = 0.2) +
    geom_alluvial_text(size = 6, color = "white") +
    theme_adobe() +
    scale_fill_manual(values = color_vec) +
    guides(fill = "none") +
    theme(legend.position = "none", axis.text = element_blank(),
          axis.title = element_blank(),
          panel.grid = element_blank(),
          panel.grid.major = element_blank())
  
  adjust_filepath <- str_c(set_filepath,".pdf")
  pdf(adjust_filepath, width = 4, height = 4, bg = "transparent")
  invisible(print(p1))
  dev.off()
  return(adjust_filepath)
}