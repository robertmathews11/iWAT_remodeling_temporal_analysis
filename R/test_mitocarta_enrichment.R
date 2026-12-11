# Load mitocarta pathways data and mitocarta pathway terms data

# Function to calculate term frequency per cluster
calculate_term_frequency <- function(cluster_genes, terms) {
  term_frequencies <- terms %>%
    rowwise() %>%
    mutate(frequency = sum(str_count(cluster_genes, fixed(all_unique_pathway_end_terms)))) %>%
    ungroup() %>%
    filter(frequency > 0)
  return(term_frequencies)
}

# Function to calculate GeneRatio per cluster
calculate_gene_ratio <- function(term_frequencies, total_possible) {
  term_frequencies <- term_frequencies %>%
    mutate(GeneRatio = (frequency / total_possible) * 100)
  return(term_frequencies)
}

# Function to process each cluster and format the output
process_mito_clusters <- function(gene_clusters_pathways, mitocarta_terms) {
  clusters <- unique(gene_clusters_pathways$Cluster)
  results <- map(clusters, function(cluster) {
    cluster_genes <- gene_clusters_pathways %>%
      filter(Cluster == cluster) %>%
      pull(full_pathway)

    term_frequencies <- calculate_term_frequency(cluster_genes, mitocarta_terms)
    total_possible <- mitocarta_terms$all_possible

    # Full join with mitocarta_terms to ensure all terms are included
    term_frequencies <- mitocarta_terms %>%
      left_join(term_frequencies, by = "all_unique_pathway_end_terms") %>%
      mutate(frequency = ifelse(is.na(frequency), 0, frequency))

    term_frequencies <- calculate_gene_ratio(term_frequencies, total_possible)

    # Extract top 5 terms by frequency and gene ratio
    top_terms_by_frequency <- term_frequencies %>%
      arrange(desc(frequency)) # slice here if needed

    top_terms_by_gene_ratio <- term_frequencies %>%
      arrange(desc(GeneRatio)) # slice here if needed

    # Combine the top terms and their associated metrics into a data frame
    combined <- data.frame(
      cluster = cluster,
      top_term_by_frequency = top_terms_by_frequency$all_unique_pathway_end_terms,
      frequency = top_terms_by_frequency$frequency,
      top_term_by_gene_ratio = top_terms_by_gene_ratio$all_unique_pathway_end_terms,
      gene_ratio = round(top_terms_by_gene_ratio$GeneRatio, 2)
    )

    return(combined)
  })

  # Combine results from all clusters into a single data frame
  results_df <- bind_rows(results)

  return(results_df)
}

# ALF Analysis
test_mitocarta_enrichment <- function(results_cluster, mitocarta_pathways, mitocarta_terms){

  pull_input <- results_cluster$expr_mean[[1]] %>% row.names()
  pull_input <- data.frame(
    Gene = pull_input,
    Cluster = results_cluster$cluster_name
  )
  
  colnames(pull_input) <- c("Gene","Cluster")
  
  pull_input <- pull_input %>%
    left_join(y = mitocarta_pathways, by = c("Gene" = "Mitocarta_gene_symbol"))
  pull_input[pull_input == "0"] <- "Unknown"
  
  res <- process_mito_clusters(pull_input, mitocarta_terms)
  
  return_res <- tibble(
    condition = results_cluster$condition,
    annotation = results_cluster$annotation,
    cluster_name = results_cluster$cluster_name,
    term_count_results = list(res)
  )
  
  return(return_res)
}
