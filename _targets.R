# MASTER Analytical Pipeline Script
## Everything is called, returned, and linked from here

# Run targets::tar_visnetwork() to view the workflow
## Add "names = contains("object")" to filter visnetwork down

# See the R/ folder for functions that this script calls
## Scripts with test_ and process_ prefix perform work on data
## Scripts with wrap_ and plot_ prefix prepare and create plots. Saved to images/figures/
## Scripts with save_ prefix write results. Saved to results/
## Scripts with read_ prefix call imported data and may perform basic formatting
## Scripts with make_ do more involved formatting to prepare their objects

### Libraries to Create the Pipeline ----
library(targets)
library(tarchetypes)
library(magrittr)
library(readr)
library(conflicted)
library(tidyverse)

conflict_prefer("filter", "dplyr")
conflict_prefer("simplify", "purrr")
conflict_prefer("unique", "base")
conflict_prefer("set_names", "purrr")
conflict_prefer("intersect", "dplyr")
conflict_prefer("select", "dplyr")
conflict_prefer("setdiff", "generics")
conflict_prefer("desc", "dplyr")
conflict_prefer("combine", "dplyr")
conflict_prefer("rename", "dplyr")

### Colors Palette for Figures ----
color_pal <- data.frame(
  cluster = str_c("cluster_",1:6),
  color = c("#0019ff","#ff0019","#bfbf47","#9840c1","#57d0ff","#ffa655"),
  fill = c("#a1a1ff","#ffa9b5","#efec8b","#d792ff","#b9ecfc","#ffd8b8")
  
)

### Font and Theme for Figures ----
extrafont::loadfonts(device = "all")

sysfonts::font_add(
  family  = "Myriad Pro",
  regular = "C:\\Users\\Rober\\AppData\\Local\\Microsoft\\Windows\\Fonts\\Myriad Pro Regular.ttf",
  bold    = "C:\\Users\\Rober\\AppData\\Local\\Microsoft\\Windows\\Fonts\\Myriad Pro Bold.ttf"
)
showtext::showtext_auto()
showtext::showtext_opts(dpi = 300)

theme_adobe <- function (){ 
  theme_bw(base_size=14) %+replace% 
    theme(
      text = element_text(family = "Myriad Pro", face = "plain",color = "black"),
      panel.background = element_blank(), #transparent panel bg
      panel.border = element_blank(),
      plot.background = element_rect(fill='transparent',color=NA), #transparent plot bg
      legend.background = element_rect(fill='transparent',color=NA), #transparent legend bg
      legend.box.background = element_rect(fill='transparent',color=NA), #transparent legend panel
      panel.grid.major = element_line(color = "black"),
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank()
    )
}

tar_source()

### Set Targets Options ----
# Make tidyverse verbs resolve before the search path inside R/ functions, so
# Bioconductor packages attached mid-pipeline (S4Vectors, AnnotationDbi, ...)
# cannot mask rename/select/filter/etc. Use pkg::fn for Bioconductor versions.
#tidy_first <- new.env(parent = globalenv())
#for (p in c("tibble", "tidyr", "stringr", "purrr", "readr", "dplyr")) {
#  for (nm in getNamespaceExports(p)) {
#    assign(nm, getExportedValue(p, nm), envir = tidy_first)
#  }
#}
#local({
#  fns <- new.env()
#  tar_source(envir = fns)
#  for (nm in ls(fns, all.names = TRUE)) {
#    obj <- fns[[nm]]
#    if (is.function(obj)) environment(obj) <- tidy_first
#    assign(nm, obj, envir = globalenv())
#  }
#})
tar_option_set(
  seed = 123,
  packages = c(
    "conflicted",
    "dendextend",
    "dplyr",
    "dynamicTreeCut",
    "eulerr",
    "GEOquery",
    "ggplot2",
    "ggsankey",
    "ggrepel",
    "gridExtra",
    "magrittr",
    "pheatmap",
    "purrr",
    "readr",
    "readxl",
    "rlang",
    "scales",
    "stringr",
    "tiABBA",
    "tibble",
    "tidyr",
    "totoInferno",
    "treemap",
    "utils")
  )

### GEO Accession and Preparation Objects ----
targets_preparation <- list(
  tar_target(file_gse, download_geo("GSE264173"), format = "file"),
  tar_file_read(expr_file, file_gse,
                read = read.delim(!!.x)),
  tar_target(expr_raw, process_geo(expr_file,"GSE264173")),
  tar_file_read(decisions, "data/decisions.txt",
                read = read_decisions(!!.x)),
  # Set the island results file from tiABBA
  tar_target(tiABBA_results, read_tiABBA(decisions), pattern = map(decisions)),
  # Find GO:BP term enrichment
  tar_file_read(file_data_go, "data/go-basic.obo",
                read = ontologyIndex::get_ontology(!!.x, propagate_relationships = c("is_a","part_of"), extract_tags = "everything")),
  tar_file_read(file_data_mgi, "data/MOUSE-mod.gaf",
                read = read_tsv(!!.x, col_names = F, skip = 4)),
  tar_file_read(mitocarta_pathways, "data/mitocarta_pathways",
                read = readRDS(!!.x)),
  tar_file_read(mitocarta_terms, "data/mitocarta_pathways_terms.xlsx",
                read = read_excel(!!.x))
)
### Annotation Group + Condition "island" Objects ----
targets_island <- list(
  tar_target(
    results_island, process_island(decisions, expr_raw, tiABBA_results),
    pattern = map(decisions, tiABBA_results)),
  # Plot by islands
  tar_target(plots_island, wrap_island(results_island),
             pattern = map(results_island), format = "file")
)
### Cross-Condition Comparison "condition" Objects ----
targets_condition <- list(
  # Prepare the cross-condition comparisons
  tar_group_by(units_condition, results_island, annotation),
  tar_target(results_condition, process_condition(units_condition, expr_raw),
             pattern = map(units_condition)),
  # Plot annotations, grouped by condition
  tar_target(plots_condition, wrap_condition(results_condition),
             pattern = map(results_condition), format = "file"),
  tar_target(table_cluster_assignment, save_cluster_assignment(results_condition, row.names(expr_raw)),
             pattern = map(results_condition), format = "file")
)
### Isolated Cluster "cluster" Objects ----
targets_cluster <- list(
  # Prepare the individual clusters
  tar_target(results_cluster, process_cluster(results_island, data_go = file_data_go, data_mgi = file_data_mgi)),
  # Plot by cluster
  tar_target(plots_cluster, wrap_cluster(results_cluster),
             pattern = map(results_cluster), format = "file"),
  
  # Identify top representative genes for clusters
  tar_target(results_representatives, process_representatives(results_cluster, expr_raw),
             pattern = map(results_cluster)),
  tar_group_by(export_representatives, results_representatives, annotation),
  tar_target(file_representatives, save_representatives(export_representatives),
             pattern = map(export_representatives), format = "file"),
  
  # Run MitoCarta3.0 term counts
  tar_target(input_count_mat, results_cluster[results_cluster$annotation == "MAT",]),
  tar_target(mito_enrichment, test_mitocarta_enrichment(input_count_mat, mitocarta_pathways, mitocarta_terms),
             pattern = map(input_count_mat)),
  tar_group_by(export_mito_enrichment, mito_enrichment, condition),
  tar_target(file_mito_enrichment, save_mitocarta_enrichment(export_mito_enrichment),
             pattern = map(export_mito_enrichment), format = "file"),

  # Export GO count and enrichment results
  tar_group_by(export_results_cluster, results_cluster, condition, annotation),
  tar_target(file_results_cluster, save_go_results(export_results_cluster),
             pattern = map(export_results_cluster), format = "file")
  
)
### TFEG Targets "tfeg_targets" Objects ----
targets_tfeg_targets <- list(
  # Find coexpressed transcription factor targets, plot enrichment
  tar_target(units_tfeg, results_cluster[results_cluster$annotation == "TFEG",]),
  tar_target(results_tfeg_targets, process_tfeg_targets(units_tfeg, expr_raw, data_go = file_data_go, data_mgi = file_data_mgi),
             pattern = map(units_tfeg)),
  tar_target(plots_tfeg_targets, wrap_tfeg_targets(results_tfeg_targets),
             pattern = map(results_tfeg_targets), format = "file"),
  
  tar_group_by(export_tfeg_targets, results_tfeg_targets, condition),
  tar_target(file_tfeg_targets, save_tfeg_targets(export_tfeg_targets),
             pattern = map(export_tfeg_targets), format = "file"),
  
  tar_group_by(export_enrichment_tfeg_targets, results_tfeg_targets, condition),
  tar_target(file_enrichment_tfeg_targets, save_go_results(export_enrichment_tfeg_targets),
             pattern = map(export_enrichment_tfeg_targets), format = "file")
)
### Quadrant designation and HOMER motif preparation "quadrant" Objects ----
targets_quadrant <- list(
  # Plot the total reorganization
  tar_target(results_quadrant, process_quadrant(results_condition, expr_raw)),
  tar_target(plots_quadrant, wrap_quadrant(results_quadrant),
             format = "file"),
  
  tar_target(units_quadrant, make_quadrant_units(results_quadrant[["extremes_ratio"]], expr_raw)),
  tar_target(results_enrichment_motif, process_quadrant_units(units_quadrant, expr_raw, data_go = file_data_go, data_mgi = file_data_mgi),
             pattern = map(units_quadrant)),
  tar_target(plots_enrichment_motif, plot_go_dotplot(results_enrichment_motif$go_enrichment[[1]],
                                                     set_filepath = file.path("images/quadrant",str_c(results_enrichment_motif$cluster_name[[1]],"_go_enrichment"))),
             pattern = map(results_enrichment_motif), format = "file"),
  
  tar_target(file_enrichment_motif, save_go_results(results_enrichment_motif),
             format = "file"),
  tar_target(export_motif, save_motif_input(units_quadrant), pattern = map(units_quadrant), format = "file"),
  tar_target(export_bg, save_motif_bg(expr_raw), format = "file"),
  tar_target(file_quadrant_results, save_quadrant_results(results_quadrant),
             format = "file")
)
### HOMER Motif "motif" Objects ----
targets_motif <- list(
  # Prepare qudrant inputs for HOMER test
  tar_target(names_motif_enrichment, read_motif_enrichment(units_quadrant$cluster_name)),
  tar_file_read(units_quadrant_enrichment, "results/homer_motif_enrichment/bg_genes/knownInstances/bg_genes_known_instances.txt",
                read = read_motif_instances(!!.x, names_motif_enrichment)),
  tar_target(results_motif_enrichment, process_motif(units_quadrant_enrichment, names_motif_enrichment,
                                                     results_condition[results_condition$annotation == "Transcriptome",],
                                                     expr_raw)),
  tar_target(plots_motif_enrichment, wrap_motif(results_motif_enrichment), format = "file"),
  tar_target(file_results_motif, write_csv(results_motif_enrichment, file = "results/motif_z_statistic.csv")),

  tar_target(file_string_input, save_motif_carriers(units_quadrant_enrichment, results_motif_enrichment, results_condition, save_family = "ETS"),
             format = "file")
)
### Total Analytical Pipeline ----

targets <- list(
targets_preparation,
targets_island,
targets_condition,
targets_cluster,
targets_tfeg_targets,
targets_quadrant,
targets_motif
)
