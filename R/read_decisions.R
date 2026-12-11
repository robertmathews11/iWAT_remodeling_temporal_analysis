read_decisions <- function(decisions){
  readr::read_delim(decisions, 
                    delim = "\t", escape_double = FALSE, 
                    trim_ws = TRUE) %>%
    as.data.frame()
}