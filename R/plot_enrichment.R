plot_enrichment <- function(input_enrichment, input_color, input_filepath){
  
  breaks_x_all <- seq(
    min(input_enrichment[["RichFactor"]]),
    max(input_enrichment[["RichFactor"]]),
    by = abs(max(input_enrichment[["RichFactor"]]) - min(input_enrichment[["RichFactor"]])) / 3
  )
  breaks_x <- round(breaks_x_all,3)
  
  if(length(unique(breaks_x)) < 4){
    breaks_x <- round(breaks_x_all,5)
  }
  
  p2 <- ggplot(input_enrichment, aes(x = RichFactor, y = Description, size = GeneRatio, color = zScore)) +
    geom_point() +
    scale_color_continuous(palette = c("purple", "red")) +
    scale_size_continuous(range = c(6, 12)) +
    scale_x_continuous(breaks = breaks_x) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 35)) +
    labs(x = "RichFactor", y = NULL, size = "Ratio") +
    guides(size = guide_legend(order = 1),
           color = guide_colorbar(order = 2)) +
    theme_adobe() +
    theme(axis.text.x = element_text(hjust = 0.5, size = rel(2), color = "black"),
          axis.title.x = element_text(size = rel(2)),
          axis.text.y = element_text(size = rel(2), color = "black",),
          plot.background = element_rect(linewidth = 4, color = input_color,),
          legend.text = element_text(size = rel(1.2))
    )
  pdf(file = input_filepath, width = 10, height = 5.5, bg = "transparent", compress = FALSE)
  invisible(print(p2))
  dev.off()
  
  return(input_filepath)
}