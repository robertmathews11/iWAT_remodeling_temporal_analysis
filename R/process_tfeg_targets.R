process_tfeg_targets <- function(input_results, expr_raw, ...){

  input_expression <- input_results$expr_mean[[1]]
  input_cluster <- input_expression %>%
    row.names()
  input_cluster <- data.frame(
    gene = input_cluster,
    cluster = input_results$cluster_name[[1]]
  )
  
  input_transcriptome <- expr_raw %>%
    normalize_raw(input_condition = input_results$condition[[1]]) %>%
    filter(!row.names(.) %in% input_cluster$gene)
  
  all_tf <- dorothea::dorothea_mm %>%
    filter(tf %in% input_cluster$gene) %>%
    filter(target %in% row.names(input_transcriptome))
  
  tf_res <- input_expression %>%
    row.names() %>%
    map_dfr(\(gene_i){
      tf_mat <- input_expression[gene_i,] %>% as.numeric()
      tf_pairs <- all_tf %>%
        filter(tf %in% gene_i)
      tf_target <- input_transcriptome %>%
        filter(row.names(.) %in% tf_pairs$target)
      
      tf_target %>%
        row.names() %>%
        map_dfr(\(target_i){
          ## Find actual correlation to the cluster
          gene_mat <- tf_target[target_i,] %>% as.matrix()
          obs_cors <- cor(tf_mat, t(gene_mat))
          obs_mean <- mean(obs_cors)
          
          # Take permutations
          perms <- combinat::permn(ncol(gene_mat))
          null_means <- vapply(perms, function(perm) {
            tf_order <- tf_mat[perm]
            mean(cor(tf_order, t(gene_mat)))
          }, numeric(1))
          
          data.frame(
            observed_cor = obs_mean,
            null_median = median(null_means),
            null_mean = mean(null_means),
            null_sd = sd(null_means),
            null_iqr = IQR(null_means),
            p_value = mean(null_means >= obs_mean),
            tf = gene_i,
            target = target_i
          )
        })
    }, .progress = TRUE)
  
  tf_keep <- tf_res %>%
    filter(p_value < 0.01) %>%
    left_join(input_cluster, by = c("tf" = "gene"))

  tf_reverse_res <- tf_keep %>%
    distinct(cluster) %>%
    pmap(\(cluster_i){
      cluster_pick <- tf_keep %>%
        filter(cluster == cluster_i)
      tf_names <- cluster_pick %>%
        arrange(desc(p_value)) %>%
        filter(!duplicated(target)) %>%
        dplyr::select(tf, target)
      
      expr_filter <- input_transcriptome %>%
        filter(row.names(.) %in% cluster_pick$target)
      expr_cluster <- input_expression %>%
        filter(row.names(.) %in% cluster_pick$tf)
      
      test_cor_stats(expr_cluster, expr_filter) %>%
        list_c() %>%
        mutate(
          cluster = cluster_i,
        ) %>%
        left_join(tf_names, by = c("gene" = "target"))
    })
  
  tf_keep_effect <- tf_reverse_res %>%
    list_c() %>%
    filter(p_value < 0.01) %>%
    arrange(p_value) %>%
    filter(!duplicated(gene)) %>%
    mutate(condition = input_results$condition[[1]])
  
  pull_expr <- expr_raw %>%
    normalize_raw(input_condition = input_results$condition[[1]]) %>%
    filter(row.names(.) %in% tf_keep_effect$gene)
  
  return_res <- tibble(
    condition = input_results$condition[[1]],
    annotation = "TFEG_targets",
    cluster_name = input_results$cluster_name[[1]],
    expr_mean = list(pull_expr),
    perm_stats = list(tf_keep_effect)
  )
  
  res_count <- test_go_count(gene_symbol = pull_expr %>% row.names(),
                               input_universe = row.names(expr_raw),
                               ...)
  res_enrichment <- test_go_enrichment(gene_symbol = pull_expr %>% row.names(),
                                    input_universe = expr_raw %>% row.names())
  
  
  tibble(
    return_res,
    go_enrichment = list(res_enrichment),
    go_count = list(res_count)
  )
}
