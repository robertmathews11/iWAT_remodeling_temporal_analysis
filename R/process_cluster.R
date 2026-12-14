process_cluster <- function(input_results, ...){
  input_results %>%
    pmap_dfr(\(condition, annotation, expr_mean, clusters, total_annotation){
      clusters %>%
        distinct(cluster) %>%
        pmap_dfr(\(cluster_i){
          
          # Pull the genes
          pull_genes <- clusters %>%
            filter(cluster == cluster_i) %>%
            dplyr::select(gene) %>%
            deframe()
          
          pull_expr <- expr_mean %>%
            filter(row.names(.) %in% pull_genes)
          
          
          # Create a tibble for cluster results to return
          res_return <- tibble(
            condition = condition,
            annotation = annotation,
            cluster_name = cluster_i,
            expr_mean = list(pull_expr),
            total_annotation = list(total_annotation)
          )
          

          # Run GO enrichment and term counts for the cluster
          res_count <- test_go_count(gene_symbol = pull_expr %>% row.names(),
                                       input_universe = total_annotation,
                                       ...)
          res_enrichment <- test_go_enrichment(gene_symbol = pull_expr %>% row.names(), 
                                            input_universe = total_annotation)
          
          
          # Return the data
          tibble(
            res_return,
            go_enrichment = list(res_enrichment),
            go_count = list(res_count)
          )
        })
    }, .progress = TRUE)
}
