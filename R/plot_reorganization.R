plot_reorganization <- function(input_1, input_2, reverse_order = FALSE, set_filepath){
  
  
  input_1 <- input_1 %>%
    mutate(x = 1, y = rev(seq_len(n())))
  
  input_2 <- if(reverse_order == TRUE){
    input_2 %>%
      mutate(x = 2, y = seq_len(n()))
  }else{
    input_2 %>%
      mutate(x = 2, y = rev(seq_len(n())))
  }
  
  # Links only for genes present in both conditions; colored by ALF cluster
  links <- inner_join(
    input_1 %>% dplyr::select(gene, x, y, color),
    input_2 %>% dplyr::select(gene, xend = x, yend = y),
    by = "gene"
  )
  
  set_alpha <- if(nrow(input_1) > 2000){
    0.15
  } else {
    0.3
  }
  
  # Unique genes drawn last so they sit on top
  p1 <- ggplot() +
    ggforce::geom_diagonal(
      data = links,
      aes(x = x, y = y, xend = xend, yend = yend, color = color),
      alpha = set_alpha, linewidth = 0.3
    ) +
    scale_color_identity() +
    scale_x_continuous(breaks = c(1, 2)) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(
      panel.background = element_rect(fill = "transparent", colour = NA),
      plot.background = element_rect(fill = "transparent", colour = NA),
      panel.grid = element_blank(),
      panel.border = element_blank(),
      plot.margin = unit(c(0, 0, 0, 0), "null"),
      panel.margin = unit(c(0, 0, 0, 0), "null"),
      axis.ticks = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      axis.line = element_blank(),
      legend.position = "none",
      axis.ticks.length = unit(0, "null"),
      axis.ticks.margin = unit(0, "null"),
      legend.margin = unit(0, "null")
    )
  
  adjust_filepath <- str_c(set_filepath, ".pdf")
  pdf(adjust_filepath, width = 6, height = 8)
  invisible(print(p1))
  dev.off()
  
  return(adjust_filepath)
}
