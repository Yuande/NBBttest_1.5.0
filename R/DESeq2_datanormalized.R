DESeq2_datanormalized <- function(countdata, nci, r1, r2, group) {
  options(warn = -1)
  
  r <- r1 + r2
  data1 <- countdata[, (nci + 1):(nci + r)]
  
  # 1. Clean NA values
  original_row_count <- nrow(data1)
  countdata <- countdata[stats::complete.cases(data1), ]
  data1 <- countdata[, (nci + 1):(nci + r)]
  
  new_row_count <- nrow(data1)
  if (new_row_count < original_row_count) {
    message(paste("Removed", original_row_count - new_row_count, "rows containing NA values."))
  }

  # 2. Standardize data types
  data1 <- as.matrix(data1)
  storage.mode(data1) <- "integer"

  # 3. FIX: Set Factor Levels (Fixes the 'control' warning)
  # This ensures 'control' is treated as the baseline (reference)
  condition_factor <- factor(rep(group, c(r1, r2)))
  if ("control" %in% levels(condition_factor)) {
    condition_factor <- relevel(condition_factor, ref = "control")
  }

  colData <- data.frame(
    condition = condition_factor,
    row.names = colnames(data1)
  )

  # 4. Run DESeq2
  # If the 'betaparametab' error persists, try running: BiocManager::install("DESeq2")
  dds <- DESeqDataSetFromMatrix(countData = data1, 
                                colData = colData, 
                                design = ~ condition)
  
  dds <- estimateSizeFactors(dds)

  normalized_counts <- counts(dds, normalized = TRUE)
  normal_counts <- cbind(as.data.frame(countdata[, 1:nci, drop = FALSE]), 
                         normalized_counts)
  
  return(normal_counts)
}
