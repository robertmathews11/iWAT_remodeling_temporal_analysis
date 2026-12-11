process_geo <- function(count_data, geo_name){
  library(GEOquery)        # For downloading GEO data
  
  sample_info <- getGEO(GEO = geo_name, GSEMatrix = TRUE)
  sample_info <- pData(sample_info[[1]])
  

  sample_info <- data.frame(
    SampleID = sample_info$title,
    Treatment = sample_info$characteristics_ch1.3,
    Time = sample_info$characteristics_ch1.4
  )
  sample_info <- sample_info %>%
    mutate(SampleID = str_split_i(SampleID, "\\s",2),
           Treatment = str_split_i(Treatment, "\\s",2),
           Time = str_split_i(Time, "\\s",2))
  
  rownames(sample_info) <- sample_info$SampleID
  
  # Change time to ZT
  sample_info[sample_info == "8AM"] <- 0
  sample_info[sample_info == "12PM"] <- 4
  sample_info[sample_info == "4PM"] <- 8
  sample_info[sample_info == "8PM"] <- 12
  sample_info[sample_info == "12AM"] <- 16
  sample_info[sample_info == "4AM"] <- 20
  
  # Save sample_info table
  #Remove unnecessary count data
  count_data <- cbind(count_data[,c(1,50)], count_data[,c(2:49)])
  count_data <- cbind(count_data[, c(1, 2)], count_data[, rownames(sample_info)])
  # Remove rows with missing values
  count_data[is.na(count_data)] <- 0
  
  smallestGroupSize <- 24
  keep <- rowSums(count_data[, -c(1, 2)] >= 10) >= smallestGroupSize
  count_data <- count_data[keep, ]
  
  # Remove duplicate gene entries (keep first occurrence)
  count_data <- count_data[!duplicated(count_data$gene_name), ]
  # Set gene IDs as row names
  rownames(count_data) <- count_data$gene_name
  
  # Extract only the count columns (remove gene ID columns)
  count_data <- count_data[, -c(1, 2)]
  
  
  # Change Times to factors, create object
  sample_info$Time <- as.character(sample_info$Time)
  sample_info$Time <- factor(sample_info$Time)
  sample_info$Treatment <- GenomicRanges::as.factor(sample_info$Treatment)
  
  # Create DESeq2 object
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_data,
    colData = sample_info,
    design = ~ Treatment + Time + Treatment:Time
  )
  
  # Size factors
  hk_idx <- which(row.names(dds) == "Tbp")
  dds <- DESeq2::estimateSizeFactors(dds, controlGenes = hk_idx)
  
  # Normalize counts
  vst_data <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE, fitType = "parametric")
  normalized_counts <- SummarizedExperiment::assay(vst_data)
  normalized_counts <- as.data.frame(normalized_counts) %>%
    filter(row.names(.) != "Tbp")
  adjust_names <- colnames(normalized_counts)
  adjust_names <- str_replace(adjust_names,"AL","alf")
  adjust_names <- str_replace(adjust_names,"TAN","tan")
  
  colnames(normalized_counts) <- adjust_names
  
  # Remove the bioconductor stuff to prevent good functions from being masked
  attached <- sub("^package:", "", grep("^package:", search(), value = TRUE))
  bioc <- attached[vapply(attached, \(p) !is.null(packageDescription(p)$biocViews), logical(1))]
  for (p in bioc) detach(paste0("package:", p), character.only = TRUE, force = TRUE)

  # Return VST counts
  return(normalized_counts)
}