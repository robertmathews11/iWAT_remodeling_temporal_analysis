process_quadrant <- function(input_condition, input_expr){
  
  # Helper functions
  score_diff_res <- function(input_data){
    
    expr_cut <- median(input_data$diff_expr, na.rm = TRUE)
    cor_cut <- 0
    
    res_plot_scored <- input_data %>%
      filter(!is.na(self_cor), !is.na(diff_expr)) %>%
      mutate(
        quadrant = case_when(
          diff_expr <  expr_cut & self_cor >= cor_cut ~ "lowexpr_highcor",
          diff_expr >= expr_cut & self_cor >= cor_cut ~ "highexpr_highcor",
          diff_expr <  expr_cut & self_cor <  cor_cut ~ "lowexpr_lowcor",
          diff_expr >= expr_cut & self_cor <  cor_cut ~ "highexpr_lowcor"
        ),
        # Put both axes on a comparable scale
        x_dist = abs(diff_expr - expr_cut) / sd(diff_expr),
        y_dist = abs(self_cor - cor_cut) / sd(self_cor),
        # Must be far from the cutoff on BOTH axes
        score = pmin(x_dist, y_dist),
        max_dist = x_dist + y_dist,
        
        expr_cut = expr_cut,
        cor_cut = cor_cut
      )
    return(res_plot_scored)
  }
  find_extremes <- function(input_data){
    
    pull_ratio <- input_data %>%
      group_by(quadrant) %>%
      count(quadrant) %>%
      mutate(n_ratio = round(n * 0.05))
    
    unique(input_data$quadrant) %>%
      map(\(quadrant_i){
        pull_quadrant <- input_data %>%
          filter(quadrant == quadrant_i)
        
        res_ratio <- if(str_detect(quadrant_i,"lowexpr")){
          pull_quadrant %>%
            slice_max(max_dist, n = pull_ratio[pull_ratio$quadrant == quadrant_i,"n_ratio"] %>% deframe(), with_ties = F)
        }else{
          pull_quadrant %>%
            slice_max(score, n = pull_ratio[pull_ratio$quadrant == quadrant_i,"n_ratio"] %>% deframe(), with_ties = F)
        }
        res_top <- if(str_detect(quadrant_i,"lowexpr")){
          pull_quadrant %>%
            slice_max(max_dist, n = 5, with_ties = F)
        }else{
          pull_quadrant %>%
            slice_max(score, n = 5, with_ties = F)
        }
        res_grouped <- if(str_detect(quadrant_i,"lowexpr")){
          pull_quadrant %>%
            group_by(annotation) %>%
            slice_max(max_dist, n = 5, with_ties = F) %>%
            ungroup()
        }else{
          pull_quadrant %>%
            group_by(annotation) %>%
            slice_max(score, n = 5, with_ties = F) %>%
            ungroup()
        }
        
        res_ratio <- data.frame(
          gene = res_ratio$gene,
          quadrant = quadrant_i
        )
        
        return(list("Ratio" = res_ratio, "Top" = res_top, "Grouped" = res_grouped))
      }) %>% set_names(nm = unique(input_data$quadrant)) %>%
      list_transpose()
  }
  
  # Combine the expression differences from process_condition
  res_combined <- input_condition %>%
    distinct(annotation, clusters, expression_diff) %>%
    pmap(\(annotation_i, clusters_i, expression_diff_i){
      expression_diff_i %>%
        mutate(annotation = annotation_i) %>%
        left_join(y = clusters_i, by = "gene")
      
    }) %>%
    list_rbind() %>%
    dplyr::select(c("gene","diff_expr", "diff_amp", "self_cor", "annotation", "alf_cluster", "tan_cluster"))
  
  # Isolate annotation group genes for label preference
  unique_annotation_set <- res_combined %>%
    filter(annotation != "Transcriptome") %>%
    dplyr::select(gene) %>%
    deframe() %>%
    unique()
  
  # Prepare data for plotting
  res_combined <- rbind(
    res_combined %>% filter(annotation != "Transcriptome"),
    res_combined %>% filter(annotation == "Transcriptome") %>% filter(!gene %in% unique_annotation_set)
  ) %>% filter(!duplicated(gene))
  
  res_plot_scored <- res_combined %>%
    score_diff_res()

  # Find extremes
  extremes <- find_extremes(res_plot_scored)
  
  # Find expression for examples
  diff_expr_genes <- res_plot_scored %>%
    slice_max(diff_expr, n = 3) %>%
    dplyr::select(gene) %>%
    mutate(quadrant = "diff_expr")
  extremes_genes <- extremes[["Top"]] %>%
    list_c() %>%
    dplyr::select(gene, quadrant) %>%
    rbind(diff_expr_genes)
  
  extremes_ratio <- extremes[["Ratio"]] %>%
    list_c() %>%
    rbind(diff_expr_genes)
  
  # Pull expression from each condition
  extremes_expr <- unique(input_condition$condition[[1]]) %>%
    map(\(condition_i){
      group_raw_expr(input_expr, condition_i) %>%
        filter(row.names(.) %in% extremes_genes$gene | row.names(.) %in% c("Noct","Sik2","Elac1","Plscr1","Msx1","Loxl3","Cyp4f17")) %>%
        mutate(condition = condition_i) %>%
        rownames_to_column(var = "gene") %>%
        left_join(extremes_ratio, by = "gene")
    }) %>% list_c()

  res_plot_scored <- res_plot_scored %>%
    mutate(extreme_identity = case_when(
      gene %in% list_c(extremes[["Top"]])$gene ~ "Top 5 Overall",
      gene %in% list_c(extremes[["Grouped"]])$gene ~ "Top 5 within Annotation",
      gene %in% list_c(extremes[["Ratio"]])$gene ~ "Top 5%",
      .default = "Not Extreme"
    ))
  
  # Return res for plots and tables
  res <- list(
    quadrant_data = res_plot_scored,
    extremes_top = extremes[["Top"]] %>% list_c(),
    extremes_grouped = extremes[["Grouped"]] %>% list_c(),
    extremes_expr = extremes_expr,
    diff_expr_genes = diff_expr_genes$gene,
    extremes_ratio = extremes[["Ratio"]] %>% list_c()
  )
  return(res)
}