test_go_count <- function(gene_symbol, input_universe, data_go, data_mgi){
  
  # Prepare data.frame to search against
  go_name_df <- data.frame(
    go_id = data_go$id,
    go_name = data_go$name
  )
  # Filter down to GO:BP terms
  bp_root <- "GO:0008150"
  data_terms <- ontologyIndex::get_descendants(data_go, bp_root)
  data_terms <- data_terms[!data_go$obsolete[data_terms]]
  
  # Prepare MGI annotation to connect gene symbols
  data_mgi <- data_mgi %>%
    filter(!str_detect(X4, "NOT"))
  data_mgi <- data_mgi[,c(3,5)]
  colnames(data_mgi) <- c("gene_id", "go_id")
  
  data_mgi <- data_mgi %>%
    filter(go_id %in% data_terms) %>%
    filter(gene_id %in% input_universe) %>%
    distinct(gene_id, go_id) %>%
    (\(d) split(d$go_id, d$gene_id))()
  
  # Map the input symbols
  input_compare <- gene_symbol
  set_universe <- names(data_mgi)
  set_compare   <- intersect(input_compare, set_universe)
  
  # Count total used in term count
  total_obs <- length(set_compare)
  total_bg <- length(set_universe)
  
  count_terms <- function(genes, ont = data_go, annotation = data_mgi) {
    sets <- annotation[genes]
    freq <- ontologyIndex::get_term_frequencies(ont, sets)
    tibble(go_id = names(freq), n = round(freq * length(sets)))
  }
  
  # Find term counts
  counts <- count_terms(set_compare) %>%
    rename(n_obs = n) %>%
    inner_join(count_terms(set_universe) %>% rename(n_bg = n), by = "go_id") %>%
    filter(go_id %in% data_terms) %>%
    left_join(y = go_name_df, by = "go_id") %>%
    mutate(RichFactor = n_obs / n_bg,
           FoldEnrich = ((n_obs / total_obs) / (n_bg / total_bg))
    )

  # Add levels to each term
  go_levels <- function(ont, root) {
    ids   <- ont$id
    min_d <- max_d <- setNames(rep(NA_integer_, length(ids)), ids)
    frontier <- root
    lvl <- 1L
    while (length(frontier) > 0) {
      max_d[frontier] <- lvl                       # overwritten as deeper paths are found
      new <- frontier[is.na(min_d[frontier])]
      min_d[new] <- lvl                            # first time reached = shortest path
      frontier <- unique(unlist(ont$children[frontier], use.names = FALSE))
      lvl <- lvl + 1L
    }
    tibble(go_id = ids, min_level = min_d, max_level = max_d) %>%
      filter(!is.na(min_level))
  }
  
  bp_levels <- go_levels(data_go, bp_root) %>%
    left_join(go_name_df, by = "go_id")
  
  # Filter the top levels to remove broadest terms
  filter_top_levels <- bp_levels %>%
    filter(min_level == max_level) %>%
    filter(min_level < 4) %>%
    dplyr::select(go_id) %>%
    deframe()
  
  gene_term <- data_mgi[set_compare] %>%
    map(\(t) ontologyIndex::get_ancestors(data_go, t)) %>%
    enframe("gene_id", "term") %>%
    unnest(term) %>%
    filter(term %in% data_terms)
  # count(gene_term, term) matches k above
  
  filter_counts <- counts %>%
    filter(!go_id %in% filter_top_levels) %>%
    left_join(y = bp_levels %>% dplyr::select(go_id,min_level,max_level), by = "go_id")
  
  # CAT the terms onto filter_counts
  gene_term_join <- filter_counts %>%
    distinct(go_id) %>%
    pmap(\(go_id){
      res <- gene_term %>%
        filter(term == go_id) %>%
        dplyr::select(gene_id) %>%
        deframe()
      data.frame(
        go_id = go_id,
        mapped_genes = str_flatten(res, collapse = "/")
      )
    }) %>% list_c()
  
  return_res <- filter_counts %>%
    left_join(gene_term_join, by = "go_id") %>%
    mutate(total_obs = total_obs,
           total_bg = total_bg)
  
  # Remove the bioconductor stuff to prevent good functions from being masked
  attached <- sub("^package:", "", grep("^package:", search(), value = TRUE))
  bioc <- attached[vapply(attached, \(p) !is.null(packageDescription(p)$biocViews), logical(1))]
  for (p in bioc) detach(paste0("package:", p), character.only = TRUE, force = TRUE)

  return(return_res)
}