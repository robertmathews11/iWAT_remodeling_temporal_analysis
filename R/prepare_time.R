prepare_time <- function(input_expr, type_prepare, input_group = NULL){
  
  if(type_prepare == "mean"){
    input_cluster <- input_expr %>%
      dplyr::select(starts_with("zt_"))
    # Process individual cluster group
    gene_count <- nrow(input_cluster)
    numeric_sd <- apply(input_cluster, 2, sd)
    
    # Make data frame to return for plotting
    res <- data.frame(
      # Values for plotting
      expression = colMeans(input_cluster),
      var = apply(input_cluster, 2, var),
      time = colnames(input_cluster) %>% str_split_i(pattern = "_", 2) %>% as.numeric(),
      se = numeric_sd / sqrt(gene_count),
      linewidth = 2,
      linetype = 1
    )
  }
  if(type_prepare == "pivot"){
    res <- input_expr %>%
      dplyr::select(starts_with("zt_")) %>%
      rownames_to_column(var = "group") %>%
      pivot_longer(., contains("zt_"),
                   names_to = "time",
                   values_to = "expression"
      )
    res <- res %>% mutate(
      var = 0,
      time = time %>% str_split_i(pattern = "_", 2) %>% as.numeric(),
      se = 0,
      linetype = 1,
      linewidth = 1
    )
  }
  
  if(!is.null(input_group)){
    res <- res %>%
      mutate(group = input_group)
  }
  
  res_extend <- res
  res_extend <- res_extend %>% mutate(time = time + 24)
  
  res_extend_48 <- res %>%
    filter(time == 0) %>%
    mutate(time = 48)
  
  res <- rbind(res, res_extend, res_extend_48)
  
  return(res)
}