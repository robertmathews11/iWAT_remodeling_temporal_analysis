process_representatives <- function(results_cluster, expr_raw){
  
  pull_genes <- results_cluster$expr_mean[[1]] %>%
    row.names()
  
  pull_vst <- expr_raw %>%
    filter(row.names(.) %in% pull_genes) %>%
    dplyr::select(contains(results_cluster$condition))
  pull_norm <- results_cluster$expr_mean[[1]]
  
  # Reproducibility: sum of variance at each time point
  res_var <- str_split_i(colnames(pull_vst),"_",2) %>%
    unique() %>%
    map_dfr(\(time_i){
      pull_vst %>%
        dplyr::select(contains(time_i)) %>%
        apply(MARGIN = 1, var)
    }) %>% apply(MARGIN = 2, sum)
  
  res_var <- data.frame(
    gene = names(res_var),
    sum_var = res_var
  ) %>%
    arrange(desc(sum_var)) %>%
    mutate(rank_var = seq(1:length(res_var))) %>%
    mutate(rank_var = rescale(rank_var, to = c(0,1)))
  
  # Coherence: correlation with main cluster
  res_cor <- map(pull_genes,\(gene_i){
    res_gene <- cor(t(pull_norm %>% filter(row.names(.) == gene_i)),
                    y = t(pull_norm %>% filter(row.names(.) != gene_i)),
                    method = "pearson") %>%
      mean()
    
    res <- data.frame(
      gene = gene_i,
      mean_cor = res_gene
    )
    return(res)
  }) %>% list_c() %>%
    arrange(mean_cor) %>%
    mutate(rank_cor = seq(1:length(mean_cor))) %>%
    mutate(rank_cor = rescale(rank_cor, to = c(0,1)))
  
  # Abundance: mean expression over measurements
  res_total <- apply(pull_vst, 1, mean)
  res_total <- data.frame(
    gene = names(res_total),
    mean_expr = res_total
  ) %>%
    arrange(mean_expr) %>%
    mutate(rank_expr = seq(1:length(res_total))) %>%
    mutate(rank_expr = rescale(rank_expr, to = c(0,1)))
  
  # Amplitude: Max - Min VST expression
  res_amp <- data.frame(
    gene = row.names(pull_vst),
    expr_min = apply(pull_vst,1,min),
    expr_max = apply(pull_vst,1,max)
  ) %>%
    mutate(expr_amp = expr_max - expr_min) %>%
    dplyr::select(c("gene","expr_amp")) %>%
    arrange(expr_amp) %>%
    mutate(rank_amp = seq(1:nrow(pull_vst))) %>%
    mutate(rank_amp = rescale(rank_amp, to = c(0,1)))
  
  # Top 5 genes from these added metrics, scaled to 0 and 1
  res_all_ranks <- res_var %>%
    left_join(y = res_cor, by = "gene") %>%
    left_join(y = res_total, by = "gene") %>%
    left_join(y = res_amp, by = "gene")
  
  res_sum_ranks <- res_all_ranks %>%
    dplyr::select(c("gene",contains("rank")))
  res_sum_ranks <- res_sum_ranks %>%
    mutate(rank_sum = apply(res_sum_ranks %>% dplyr::select(!"gene"), 1, sum)) %>%
    dplyr::select(c("gene","rank_sum")) %>%
    left_join(y = res_all_ranks, by = "gene")
  
  res_combined <- res_sum_ranks %>%
    mutate(condition = results_cluster$condition,
           cluster = results_cluster$cluster_name,
           cluster_condition = str_c(condition,"_",cluster)) %>%
    arrange(desc(rank_sum))
  
  res_return <- tibble(
    condition = results_cluster$condition,
    annotation = results_cluster$annotation,
    cluster_name = results_cluster$cluster_name,
    ranked_representatives = list(res_combined)
  )
  
  return(res_return)
}