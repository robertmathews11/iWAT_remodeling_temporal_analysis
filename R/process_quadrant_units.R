process_quadrant_units <- function(units_quadrant, expr_raw, ...){
  res_count <- test_go_count(gene_symbol = units_quadrant$expr_mean[[1]] %>% row.names(),
                             input_universe = expr_raw %>% row.names(),
                             ...)
  res_enrichment <- test_go_enrichment(gene_symbol = units_quadrant$expr_mean[[1]] %>% row.names(), 
                                       input_universe = expr_raw %>% row.names())
  
  tibble(
    units_quadrant,
    go_enrichment = list(res_enrichment),
    go_count = list(res_count)
  )
}