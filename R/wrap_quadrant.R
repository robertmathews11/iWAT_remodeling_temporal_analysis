wrap_quadrant <- function(results_quadrant){

  # File directories
  set_filepath <- file.path("images/quadrant")
  if(!dir.exists(set_filepath)) dir.create(set_filepath)
  set_filepath_examples <- file.path(set_filepath,"example_expr")
  if(!dir.exists(set_filepath_examples)) dir.create(set_filepath_examples)

  # Helper Functions
  adjust_plot_input <- function(input_data){
    input_data %>%
      group_by(quadrant) %>%
      mutate(score = ((score - min(score)) / (max(score) - min(score)))) %>%
      ungroup() %>%
      mutate(score = score + 0.1) %>%
      mutate(score = pmin(score, 1))
  }

  # Adjust max_dist for alpha scaling
  res_plot_adjusted <- adjust_plot_input(results_quadrant[["quadrant_data"]]) %>%
    mutate(set_alpha = case_when(
      annotation != "Transcriptome" ~ pmin(score + 0.1, 1),
      annotation == "Transcriptome" ~ rescale(score, to = c(0.05,0.4))
    ))

  # Make quadrant plot
  
  # Pull colors
  pull_colors <- color_pal[1:length(unique(res_plot_adjusted$annotation)),] %>%
    dplyr::select(color) %>%
    mutate(annotation = sort(unique(res_plot_adjusted$annotation))) %>%
    rbind(data.frame(color = "grey50", annotation = "Not Extreme"))

  # Attach to extremes
  extremes_adjusted <- results_quadrant[["extremes_top"]] %>%
    mutate(diff_expr = sqrt(diff_expr)) %>%
    left_join(pull_colors, by = "annotation")
  
  # Plot quadrants
  res_quadrant <- res_plot_adjusted %>%
    mutate(diff_expr = sqrt(diff_expr)) %>%
    left_join(pull_colors, by = "annotation") %>%
    plot_quadrant(extremes_adjusted,
                  file.path(set_filepath,"quadrant_plot"))
  
  # Isolate the genes passed on to motif enrichment
  res_quadrant_extremes <- res_plot_adjusted %>%
    mutate(diff_expr = sqrt(diff_expr)) %>%
    mutate(annotation = case_when(
      !gene %in% results_quadrant$extremes_ratio$gene ~ "Not Extreme",
      .default = annotation
    )) %>%
    left_join(pull_colors, by = "annotation") %>%
    plot_quadrant(extremes_adjusted,
                  file.path(set_filepath,"quadrant_motif_extremes"))
  
  # Isolate each annotation group's genes
  res_quadrant_isolated <- unique(res_plot_adjusted$annotation) %>%
    map(\(annotation_i){
      pull_group <- res_plot_adjusted %>%
        left_join(pull_colors, by = "annotation") %>%
        mutate(diff_expr = sqrt(diff_expr)) %>%
        filter(annotation == annotation_i)
      pull_top <- results_quadrant[["extremes_grouped"]] %>%
        mutate(diff_expr = sqrt(diff_expr)) %>%
        left_join(pull_colors, by = "annotation") %>%
        filter(annotation == annotation_i)
      
      adjust_filepath <- file.path(set_filepath,str_c("quadrant_cropped_",annotation_i))
      p1 <- plot_quadrant(pull_group, pull_top, adjust_filepath)
      
      pull_ratio <- pull_group %>%
        count(quadrant) %>%
        mutate(quadrant = case_when(
          quadrant == "highexpr_lowcor" ~ "High Δ Expr,  Low Self-Cor",
          quadrant == "lowexpr_lowcor" ~ "Low Δ Expr,  Low Self-Cor",
          quadrant == "highexpr_highcor" ~ "High Δ Expr,  High Self-Cor",
          quadrant == "lowexpr_highcor" ~ "Low Δ Expr,  High Self-Cor"
        )) %>%
        mutate(label_n = n / sum(n),
               label_n = round(label_n*100,1)) %>%
        mutate(label_n = str_c(label_n,"%"))
      
      p2 <- pull_ratio %>%
        ggplot(aes(x = "", y = n, fill = quadrant)) +
        geom_bar(stat="identity", width=1, color="white") +
        coord_polar("y", start=0) +
        theme_void() + # remove background, grid, numeric labels
        geom_text(aes(label = label_n), position = position_stack(vjust = 0.5)) +
        theme(text = element_text(family = "Myriad Pro", face = "plain",color = "black"))
      pi_path <- file.path(set_filepath, str_c("pie_chart_",annotation_i,".pdf"))
      pdf(file = pi_path, bg = "transparent", width = 6, height = 6)
      invisible(print(p2))
      dev.off()
      
      p3 <- pull_ratio %>%
        ggplot(aes(x = quadrant, y = n, fill = quadrant)) +
        geom_bar(stat = "identity") +
        geom_label(aes(label = label_n), size = 4, fill = "white",
                  position = position_nudge(y = (0.05*sum(pull_ratio$n)))) +
        labs(x = "Quadrant", y = "Genes") +
        theme_adobe() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
              panel.grid.major.x = element_blank(),
              panel.grid.major.y = element_line(color = "grey50"))
      bar_path <- file.path(set_filepath, str_c("bar_chart_",annotation_i,".pdf"))
      pdf(file = bar_path, bg = "transparent", width = 6, height = 4)
      invisible(print(p3))
      dev.off()
      
      return(c(p1, pi_path, bar_path))
    }) %>% list_c()

  # Examples for diff_total
  res_examples <- results_quadrant[["extremes_expr"]] %>%
    dplyr::select(gene, quadrant) %>%
    pmap(\(gene_i, quadrant_i){
      set_path <- file.path(set_filepath_examples,str_c(quadrant_i,"_",gene_i))
      set_path <- str_remove_all(set_path, " ")
      set_path <- str_remove_all(set_path, ",")
      combine_res <- rbind(
        results_quadrant[["extremes_expr"]] %>%
          filter(gene == gene_i & condition == "alf") %>%
          prepare_time(type_prepare = "pivot") %>%
          mutate(condition = "alf", group = "alf", color = "brown", linewidth = 2),
        results_quadrant[["extremes_expr"]] %>%
          filter(gene == gene_i & condition == "tan") %>%
          prepare_time(type_prepare = "pivot") %>%
          mutate(condition = "tan", group = "tan", color = "blue", linewidth = 2)
      ) %>% mutate(fill = "pink")
      pull_lower <- combine_res %>% filter(condition == "alf") %>%
        dplyr::select(time, expression) %>%
        rename(spread_lower = expression)
      pull_upper <- combine_res %>% filter(condition == "tan") %>%
        dplyr::select(time, expression) %>%
        rename(spread_upper = expression)
      
      combine_res %>%
        left_join(pull_lower, by = "time") %>%
        left_join(pull_upper, by = "time") %>%
        plot_time(set_path,
                  ribbon = element_time_spread(set_alpha = 0.6),
                  background = element_time_background_unscaled(y_min = -Inf, y_max = Inf),
                  breaks = element_time_breaks(y_seq = waiver(), set_limits = NULL),
                  theme = element_time_theme(y_lab = "VST Counts"))
    }) %>% list_c()
  

  # Return the file paths
  return(c(res_quadrant, res_quadrant_extremes, res_quadrant_isolated, res_examples))
}
