group_raw_expr <- function(input_expr, input_condition){
  
  filter_expr <- input_expr %>% dplyr::select(contains(input_condition))
  
  data.frame(
    zt_00 = filter_expr[,str_detect(colnames(filter_expr),"8AM")] %>% apply(., 1, mean),
    zt_04 = filter_expr[,str_detect(colnames(filter_expr),"12PM")] %>% apply(., 1, mean),
    zt_08 = filter_expr[,str_detect(colnames(filter_expr),"4PM")] %>% apply(., 1, mean),
    zt_12 = filter_expr[,str_detect(colnames(filter_expr),"8PM")] %>% apply(., 1, mean),
    zt_16 = filter_expr[,str_detect(colnames(filter_expr),"12AM")] %>% apply(., 1, mean),
    zt_20 = filter_expr[,str_detect(colnames(filter_expr),"4AM")] %>% apply(., 1, mean),
    row.names = row.names(filter_expr)
  ) %>%
    as.data.frame()
}
