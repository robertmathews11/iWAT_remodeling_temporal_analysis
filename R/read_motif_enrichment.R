read_motif_enrichment <- function(units_motif){
    motif_names <- map(units_motif, \(res_i){
    pull_res <- read_tsv(file.path("results/homer_motif_enrichment",res_i,"knownResults.txt")) %>%
      filter(`P-value` < 0.1)
    if(nrow(pull_res) > 0){
      pull_res <- pull_res %>%
        mutate(cluster_name = res_i)
      return(pull_res)
    }
    else return()
  }) %>% list_c() %>%
    mutate(motif = str_split_i(`Motif Name`, "/", 1)) %>%
    distinct(motif, cluster_name)
}