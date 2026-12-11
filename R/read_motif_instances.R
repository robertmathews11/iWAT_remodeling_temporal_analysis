read_motif_instances <- function(input_file_motif_bg, names_motif_enrichment){
  bg_res <- read_tsv(input_file_motif_bg) %>%
    mutate(motif = str_split_i(`Motif Name`,"::",2)) %>%
    mutate(motif = str_split_i(motif,"/",1)) %>%
    mutate(GeneID = as.character(GeneID)) %>%
    select(GeneID, Name, motif) %>%
    set_names(nm = c("entrezid","gene", "motif"))
  unique(names_motif_enrichment$motif) %>%
    map(\(motif_i){
      bg_res %>%
        filter(motif == motif_i) %>%
        select(gene) %>%
        deframe()
    }) %>% set_names(nm = unique(names_motif_enrichment$motif))
}