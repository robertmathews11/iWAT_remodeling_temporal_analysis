save_motif_input <- function(units_motif){
  set_filepath <- file.path("results/motif_input",str_c(units_motif$cluster_name,".txt"))
  write_tsv(units_motif$results[[1]], file = set_filepath, quote = "none")
  return(set_filepath)
}