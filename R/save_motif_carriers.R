save_motif_carriers <- function(units_motif_enrichment, results_motif_enrichment, results_condition, save_family){
  set_filepath <- file.path("results/string_input")
  if(!dir.exists(set_filepath)) dir.create(set_filepath, recursive = TRUE)
  
  # Pull the cluster assignment and genes
  pull_clusters <- results_condition[results_condition$annotation == "Transcriptome",]$clusters[[1]] %>%
    mutate(alf_cluster = str_c("alf_",alf_cluster),
           tan_cluster = str_c("tan_",tan_cluster))
  pull_intersection <- pull_clusters %>%
    mutate(intersection = str_c(alf_cluster,"_",tan_cluster)) %>%
    select(gene, intersection) %>%
    na.omit()
  pull_clusters <- pull_clusters %>%
    pivot_longer(cols = contains("cluster"), values_to = "cluster") %>%
    select(!name) %>%
    na.omit()
  pull_genes <- units_motif_enrichment[str_detect(names(units_motif_enrichment),save_family)] %>%
    list_c() %>%
    unique()
  
  # Select the intersections of interest
  find_intersection <- results_motif_enrichment %>%
    filter(str_detect(motif,save_family)) %>%
    filter(z_scaled > 3)

  # Find the individual clusters in the intersections of interest
  all_units <- unique(find_intersection$intersection) %>%
    str_split(pattern = "\\.") %>%
    list_c() %>%
    unique()
  
  # Save the individual clusters that make up the intersection
  file_cluster <- all_units %>%
    map(\(intersection_i){
      adjust_filepath <- file.path(set_filepath,str_c(save_family,"_",intersection_i,"_all.tsv"))
      res <- pull_clusters %>%
        filter(cluster == intersection_i) %>%
        filter(gene %in% pull_genes) %>%
        filter(!duplicated(gene)) %>%
        select(gene)
      write_tsv(res, adjust_filepath)
      
      return(adjust_filepath)
    }) %>% list_c()
  
  # Save the total carriers for the motif family
  res_bg <- data.frame(gene = pull_genes)
  file_bg <- file.path(set_filepath, str_c(save_family,"_","all_carriers.tsv"))
  write_tsv(res_bg, file_bg)
  
  # Save the intersection specifically
  file_intersection <- unique(find_intersection$intersection) %>%
    map(\(intersection_i){
      adjust_name <- str_replace(intersection_i,"\\.","_")
      adjust_filepath <- file.path(set_filepath, str_c(save_family,"_",adjust_name,"_intersection.tsv"))
      res <- pull_intersection %>%
        filter(intersection == adjust_name) %>%
        filter(gene %in% pull_genes) %>%
        filter(!duplicated(gene)) %>%
        select(gene)
      write_tsv(res, adjust_filepath)
      
      return(adjust_filepath)
    }) %>% list_c()

  return(c(file_cluster, file_bg, file_intersection))
}