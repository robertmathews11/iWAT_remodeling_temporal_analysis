save_motif_bg <- function(expr_raw){
  
  filter_res <- data.frame(gene = row.names(expr_raw))
  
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
    select(entrezid, gene)
  
  set_filepath <- file.path("results/motif_input","bg_genes.txt")
  write_tsv(res_entrezid, file = set_filepath, quote = "none")
  return(set_filepath)
  
}