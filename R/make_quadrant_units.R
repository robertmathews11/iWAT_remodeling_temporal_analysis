make_quadrant_units <- function(results_quadrant, expr_raw){
  
  res <- unique(results_quadrant$quadrant) %>%
    map(\(quadrant_i){
      filter_res <- results_quadrant %>%
        filter(quadrant == quadrant_i)
      
      res_entrezid <- AnnotationDbi::mapIds(
        org.Mm.eg.db::org.Mm.eg.db,
        keys = filter_res$gene,
        column = "ENTREZID",
        keytype = "SYMBOL"
      )
      res_entrezid <- data.frame(
        gene = names(res_entrezid),
        entrezid = res_entrezid,
        row.names = NULL
      ) %>%
        na.omit() %>%
        dplyr::select(entrezid, gene)
      
      pull_expr <- expr_raw %>%
        filter(row.names(.) %in% filter_res$gene) %>%
        normalize_raw(input_condition = "alf")
      
      tibble(
        condition = "combined",
        annotation = "motif",
        cluster_name = quadrant_i,
        results = list(res_entrezid),
        expr_mean = list(pull_expr)
      )
    }) %>% list_c()
}