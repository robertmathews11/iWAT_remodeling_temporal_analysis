plot_go_dotplot <- function(input_results, set_filepath){
  
  input_enrichment <- input_results %>%
    mutate(log2FE = log2(FoldEnrichment)) %>%
    filter(test_type %in% c("bp","pathway"))
  if(nrow(input_enrichment) == 0){
    pdf(file = set_filepath)
    dev.off()
    return(set_filepath)
  }
  
  plot_enrichment <- input_enrichment %>% arrange(p.adjust)
  plot_enrichment <- plot_enrichment[1:5,]
  
  p1 <- plot_enrichment %>%
    dplyr::select(log2FE, Description, RichFactor, zScore) %>%
    na.omit() %>%
    ggplot(aes(x = log2FE, y = Description, size = RichFactor, color = zScore)) +
    geom_point() +
    scale_color_continuous(palette = c("purple", "red")) +
    scale_size_continuous(range = c(6, 12)) +
    scale_x_continuous(n.breaks = 4) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 30)) +
    labs(x = "log2(FE)", y = NULL, size = "Rich Factor") +
    guides(size = guide_legend(order = 1),
           color = guide_colorbar(order = 2)) +
    theme_adobe() +
    theme(text = element_text(family = "Myriad Pro", face = "plain",color = "black"),
          axis.text.x = element_text(size = rel(3), color = "black"),
          axis.title.x = element_text(size = rel(3)),
          axis.text.y = element_text(size = rel(3), color = "black", hjust = 0.5),
          legend.text = element_text(size = rel(1.4))
    )
  
  adjust_filepath <- str_c(set_filepath, ".pdf")
  pdf(file = adjust_filepath, width = 12, height = 7, bg = "transparent", compress = FALSE)
  invisible(print(p1))
  dev.off()
  
  return(adjust_filepath)
}
