test_go_enrichment <- function(gene_symbol,
                            input_universe) {
  # Set background universe to transcriptome
  universe_symbol <- input_universe
  
  # Map names to standardize inputs
  convert_names <- function(input_keys, convert_name){
    AnnotationDbi::mapIds(
      org.Mm.eg.db::org.Mm.eg.db,
      keys = input_keys,
      column = convert_name,
      keytype = "SYMBOL"
    )
  }
  
  gene_entrezid <- convert_names(gene_symbol, "ENTREZID")
  universe_entrezid <- convert_names(input_universe, "ENTREZID")
  
  gene_uniprot <- convert_names(gene_symbol, "UNIPROT")
  universe_uniprot <- convert_names(input_universe, "UNIPROT")
  
  # Common parameters for tests
  enrichment_parameters <- list(
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2,
    minGSSize = 5,
    maxGSSize = 1000
  )
  
  # GO BP
  res_go_bp <- exec(clusterProfiler::enrichGO,
    gene = gene_entrezid,
    OrgDb = org.Mm.eg.db::org.Mm.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    universe = universe_entrezid,
    !!!enrichment_parameters
  ) %>%
    clusterProfiler::simplify() %>%
    as.data.frame()
  
  # GO MF
  res_go_mf <- exec(clusterProfiler::enrichGO,
    gene = gene_entrezid,
    OrgDb = org.Mm.eg.db::org.Mm.eg.db,
    keyType = "ENTREZID",
    ont = "MF",
    universe = universe_entrezid,
    !!!enrichment_parameters
  ) %>%
    clusterProfiler::simplify() %>%
    as.data.frame()
  
  # KEGG
  res_kegg <- exec(clusterProfiler::enrichKEGG,
    gene = gene_uniprot,
    organism = "mmu",
    keyType = "uniprot",
    universe = universe_uniprot,
    !!!enrichment_parameters
  ) %>%
    as.data.frame()
  
  res_kegg <- res_kegg[,-c(1,2)]
  
  # Reactome
  res_pathway <- exec(ReactomePA::enrichPathway,
    gene = gene_entrezid,
    organism = "mouse",
    universe = universe_entrezid,
    !!!enrichment_parameters
  ) %>%
    as.data.frame()

  # Return the combines results
  combine_res <- rbind(
    res_go_bp %>% mutate(test_type = "bp"),
    res_go_mf %>% mutate(test_type = "mf"),
    res_kegg %>% mutate(test_type = "kegg"),
    res_pathway %>% mutate(test_type = "reactome")
  )
  
  # Remove the bioconductor stuff to prevent good functions from being masked
  attached <- sub("^package:", "", grep("^package:", search(), value = TRUE))
  bioc <- attached[vapply(attached, \(p) !is.null(packageDescription(p)$biocViews), logical(1))]
  for (p in bioc) detach(paste0("package:", p), character.only = TRUE, force = TRUE)

  return(combine_res)
}