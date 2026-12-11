plot_quadrant <- function(input_data, input_extremes, set_filepath){
  p1 <- input_data %>%
    ggplot(aes(diff_expr, self_cor, color = annotation,
               alpha = set_alpha, size = diff_amp)) +
    geom_point(data = input_data %>% filter(annotation == "Transcriptome")) +
    geom_point(data = input_data %>% filter(annotation != "Transcriptome")) +
    geom_vline(xintercept = sqrt(unique(input_data$expr_cut)), linetype = "dashed") +
    geom_hline(yintercept = unique(input_data$cor_cut), linetype = "dashed") +
    scale_alpha_identity() +
    scale_size_continuous(range = c(1,5)) +
    ggrepel::geom_label_repel(data = input_extremes, aes(label = gene, alpha = 0.9, fontface = "bold"),
                              size = 4, min.segment.length = 0, label.size = 0, force = 2, max.overlaps = 200) +
    geom_point(data = input_extremes, alpha = 1) +
    scale_color_manual(values = setNames(unique(input_data$color),unique(input_data$annotation))) +
    labs(x = "sqrt(Average  Δ Expression)", y = "ALF-TAN  Correlation",
         size = "Δ Amplitude", color = "Annotation") +
    theme_adobe() +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          axis.line = element_line(),
          axis.text = element_text(size = rel(1.5)))
  
  adjust_filepath <- str_c(set_filepath,".pdf")
  pdf(adjust_filepath, width = 16, height = 8)
  invisible(print(p1))
  dev.off()
  
  return(adjust_filepath)
}
