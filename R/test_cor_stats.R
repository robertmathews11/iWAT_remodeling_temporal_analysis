test_cor_stats <- function(expr_base, expr_compare){
  map(row.names(expr_compare),\(compare_name_i){
    compare_mat <- expr_compare[compare_name_i,] %>% as.numeric()
    gene_mat <- expr_base %>%
      filter(row.names(.) != compare_name_i) %>% 
      as.matrix()
    
    ## Find actual correlation to the cluster
    obs_cors <- cor(compare_mat, t(gene_mat))
    obs_mean <- mean(obs_cors)
    
    # Take permutations
    ## -1 removes first value, which is the observed order
    perms <- combinat::permn(ncol(gene_mat))[-1] 
    null_means <- vapply(perms, function(perm) {
      compare_order <- compare_mat[perm]
      mean(cor(compare_order, t(gene_mat)))
    }, numeric(1))
    
    # Calculate empirical P-value
    r_null <- length(null_means[null_means >= obs_mean])
    n_null <- length(null_means)
    p_emp <- (r_null + 1) / (n_null + 1)
    
    data.frame(
      observed_cor = obs_mean,
      null_median = median(null_means),
      null_mean = mean(null_means),
      null_sd = sd(null_means),
      null_iqr = IQR(null_means),
      p_value = p_emp,
      gene = compare_name_i
    )
  })
}