process_motif <- function(units_motif_enrichment, names_motif_enrichment, results_condition, expr_raw){
  
  # Functions
  motif_incidence <- function(motif_genes, universe) {
    
    stopifnot(is.list(motif_genes), !is.null(names(motif_genes)))
    
    universe <- unique(as.character(universe))
    # Create empty matrix of motif instances
    M <- matrix(0L, nrow = length(universe), ncol = length(motif_genes),
                dimnames = list(universe, names(motif_genes)))
    
    for (m in names(motif_genes)) {
      g      <- unique(as.character(motif_genes[[m]]))
      inside <- intersect(g, universe)
      
      # Add binary value for motif instance 
      M[inside, m] <- 1L
    }
    
    return(M)
  }
  motif_group_z <- function(M, grp) {
    
    grp <- droplevels(as.factor(grp))
    stopifnot(length(grp) == nrow(M), !anyNA(grp))
    
    N <- nrow(M)
    O <- rowsum(M, grp)                       # group x motif carrier counts
    O <- O[levels(grp), , drop = FALSE]       # guarantee row order
    n <- as.vector(table(grp))                # group sizes
    C <- colSums(M)                           # carriers per motif
    p <- C / N                                # overall prevalence per motif
    
    G <- nrow(O); K <- ncol(O)
    n_mat <- matrix(n, G, K)
    p_mat <- matrix(p, G, K, byrow = TRUE)
    
    p_in  <- O / n_mat                                  # prevalence inside group
    p_out <- sweep(-O, 2, C, "+") / (N - n_mat)         # (C - O) / (N - n)
    
    se <- sqrt(p_mat * (1 - p_mat) * (1 / n_mat + 1 / (N - n_mat)))
    z  <- (p_in - p_out) / se
    z[!is.finite(z)] <- 0        # motif absent or universal: contributes nothing
    
    dimnames(z) <- list(levels(grp), colnames(M))
    z
  }
  motif_omnibus_stat <- function(M, grp) {
    sum(motif_group_z(M, grp)^2)
    }
  permute_grouping <- function(grp, strata = NULL) {
    if (is.null(strata)) return(grp[sample.int(length(grp))])
    out <- grp
    for (idx in split(seq_along(grp), strata)) out[idx] <- grp[sample(idx)]
    out
  }
  motif_omnibus_test <- function(M, grp, n_perm = 10000L, strata = NULL,
                                 seed = NULL) {
    
    if (!is.null(seed)) set.seed(seed)
    grp <- droplevels(as.factor(grp))
    
    z_obs    <- motif_group_z(M, grp)
    stat_obs <- sum(z_obs^2)
    
    null <- vapply(seq_len(n_perm), function(i) {
      motif_omnibus_stat(M, permute_grouping(grp, strata))
    }, numeric(1))
    
    list(
      statistic   = stat_obs,
      p_value     = (sum(null >= stat_obs) + 1) / (n_perm + 1),
      null        = null,
      null_mean   = mean(null),
      null_q95    = stats::quantile(null, 0.95),
      z           = z_obs,                 # the decomposition / heatmap matrix
      n_perm      = n_perm,
      universe_n  = nrow(M),
      group_sizes = table(grp),
      stratified  = !is.null(strata)
    )
  }
  motif_z_table <- function(fit) {
    z <- fit$z
    data.frame(
      group = rep(rownames(z), times = ncol(z)),
      motif = rep(colnames(z), each = nrow(z)),
      z     = as.vector(z),
      stringsAsFactors = FALSE
    )
  }
  create_motif_group_all <- function(input_motif_names){
    input_motif_names %>%
      map(\(motif_i){
        pull_res <- motif_genes[[motif_i]]
        gene_names %>%
          filter(gene_id %in% pull_res) %>%
          na.omit() %>%
          select(gene) %>%
          deframe() %>%
          unique()
      }) %>% list_c() %>% unique()
  }
  
  bg_res <- data.frame(gene = row.names(expr_raw))
  bg_universe <- AnnotationDbi::mapIds(
    org.Mm.eg.db::org.Mm.eg.db,
    keys = bg_res$gene,
    column = "ENTREZID",
    keytype = "SYMBOL"
  )
  bg_universe <- data.frame(
    gene = names(bg_universe),
    entrezid = bg_universe,
    row.names = NULL
  ) %>%
    na.omit() %>%
    select(gene) %>%
    deframe()
  
  
  # Prepare the cluster and genes
  cluster_assignment <- results_condition$clusters[[1]] %>%
    mutate(alf_cluster = str_c("alf_",alf_cluster),
           tan_cluster = str_c("tan_",tan_cluster)) %>%
    filter(gene %in% bg_universe)
  cluster_assignment[is.na(cluster_assignment)] <- "unique"
  
  motif_instance_matrix <- motif_incidence(units_motif_enrichment, bg_universe)
  
  # B3  transition structure, conditioned on where genes started
  motif_z_statistic <- motif_omnibus_test(motif_instance_matrix[cluster_assignment$gene, ],
                           interaction(cluster_assignment$alf_cluster, cluster_assignment$tan_cluster, drop = TRUE),
                           strata = cluster_assignment$alf_cluster)
  res_motif_table <- motif_z_table(motif_z_statistic) %>%
    left_join(names_motif_enrichment, by = "motif") %>%
    rename(intersection = group, quadrant = cluster_name) %>%
    mutate(z_scaled = (log2(1 + abs(z))) * sign(z)) %>%
    mutate(z_scaled = round(z_scaled, digits = 2))

  return(res_motif_table)
  
}