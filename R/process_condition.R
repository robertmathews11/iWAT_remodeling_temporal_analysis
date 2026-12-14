# Map across each condition to combine them
process_condition <- function(units_condition, expr_raw){
  
  # Find all the genes
  all_genes <- units_condition$clusters %>%
    list_c() %>%
    dplyr::select(gene) %>%
    unique()
  
  # Create annotation for cluster-gene
  res_clusters <- units_condition %>%
    distinct(condition) %>%
    pmap(\(condition_i){
      pull_res <- units_condition[units_condition$condition == condition_i,]
      pull_res <- pull_res$clusters[[1]]
      
      lost_genes <- all_genes %>%
        filter(!gene %in% pull_res$gene) %>%
        mutate(cluster = NA_character_)
      pull_res <- rbind(pull_res, lost_genes) %>%
        arrange(gene)
      
      pull_res[str_c(condition_i,"_cluster")] <- pull_res$cluster
      pull_res <- pull_res %>% dplyr::select(!"cluster")
      return(pull_res)
    }) %>% list_cbind() %>%
    dplyr::select(!"gene...3")
  colnames(res_clusters)[1] <- "gene"
  
  # Pull expression, add the condition, gene, and cluster
  res_expression <- units_condition %>%
    distinct(condition) %>%
    pmap(\(condition_i){
      pull_expr <- units_condition[units_condition$condition == condition_i,]
      pull_expr <- pull_expr$expr_mean[[1]]
      
      filter_clusters <- res_clusters %>%
        dplyr::select(c(contains(condition_i), "gene")) %>%
        na.omit()
      filter_clusters$clusters <- filter_clusters[[str_c(condition_i,"_cluster")]]
      filter_clusters <- filter_clusters %>%
        dplyr::select(!contains(condition_i))
      
      res <- pull_expr %>%
        rownames_to_column(var = "gene") %>%
        mutate(condition = condition_i) %>%
        left_join(y = filter_clusters, by = "gene")
    }) %>% list_c()
  
  # Find mean expression over time differences
  intersect_raw <- res_expression %>%
    distinct(condition) %>%
    pmap(\(condition_i){
      filter_res <- expr_raw %>%
        dplyr::select(contains(condition_i)) %>%
        filter(row.names(.) %in% all_genes$gene) %>%
        group_raw_expr(input_condition = condition_i)
      
      filter_res <- filter_res[all_genes$gene,]
      
      res_min <- apply(filter_res, 1, min)
      res_max <- apply(filter_res, 1, max)
      res_mean <- apply(filter_res, 1, mean)
      
      tibble(
        gene = row.names(filter_res),
        mean_total = res_mean,
        min_expr = res_min,
        rel_diff = res_mean - res_min,
        expr_group = list(filter_res),
        expr_amp = res_max - res_min
      )
    })

  res_diff <- data.frame(
    gene = intersect_raw[[1]]$gene,
    diff_expr = abs(intersect_raw[[1]]$mean_total - intersect_raw[[2]]$mean_total),
    min_expr = pmin(intersect_raw[[1]]$min_expr, intersect_raw[[2]]$min_expr),
    diff_amp = abs(intersect_raw[[1]]$expr_amp - intersect_raw[[2]]$expr_amp),
    self_cor = diag(cor(t(intersect_raw[[1]]$expr_group[[1]]), t(intersect_raw[[2]]$expr_group[[1]]), method = "pearson")),
  row.names = NULL) %>%
    mutate(diff_amp = diff_amp / min_expr)
  
  # Find the cluster intersections
  gene_combos <- units_condition %>%
    dplyr::select(condition, clusters) %>%
    pmap(\(condition_i, clusters_i){
      res <- clusters_i %>%
        mutate(cluster = str_c(condition_i,"_",cluster))
      return(res)
    }) %>%
    list_c() %>%
    distinct(gene, cluster) %>%
    group_by(gene) %>%
    summarise(combo = paste(sort(unique(cluster)), collapse = "&"), .groups = "drop") %>%
    count(combo)
  
  gene_combos <- gene_combos %>%
    mutate(combo = ifelse(str_detect(combo, "&"), combo, str_c(combo,"_unique")))
  
  res <- tibble(
    annotation = units_condition$annotation[[1]],
    condition = list(units_condition$condition),
    clusters = list(res_clusters),
    expression = list(res_expression), # expression w/ rownames, grouped by condition
    expression_diff = list(res_diff), # gene, difference
    combos = list(gene_combos)
  )
}
