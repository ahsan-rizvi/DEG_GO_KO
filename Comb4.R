# Complete DGE Analysis Script with PDF Report
# Ahsan @ UPSC

# Load required libraries
library(readxl)
library(DESeq2)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(EnhancedVolcano)
library(pheatmap)
library(clusterProfiler)
library(org.Mm.eg.db)
library(AnnotationDbi)
library(DOSE)
library(RColorBrewer)
library(ggfortify)  # For PCA plotting
library(reshape2)   # For data manipulation

# Set seed for reproducibility
set.seed(123)

# Read the Excel files
cat("Reading data files...\n")
file_path <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/Combined_protein_Cells_raw data with intensities.xlsx"
file_path2 <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/experiment_annotation_cell_sample names.xlsx"

file_path3 <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/Combined_protein_EV_raw data with intensities.xlsx"
file_path4 <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/experiment_annotation_edited_EV_sample names details.xlsx"

data <- read_excel(file_path, sheet = "combined_protein_cell")
data2 <- read_excel(file_path2)

data3 <- read_excel(file_path3)
data4 <- read_excel(file_path4)

# Data preprocessing
cat("Preprocessing data...\n")
head(data)
cat("\nData column structure:\n")
data.frame(Number = seq_along(names(data)), Name = names(data))

cat("\nData3 column structure:\n")
data.frame(Number = seq_along(names(data3)), Name = names(data3))

# Create common table for DGE analysis
cat("Creating common intensity table for DGE analysis...\n")
cat("Data dimensions:", dim(data), "\n")
cat("Data3 dimensions:", dim(data3), "\n")

# Find common proteins between both datasets
# Assuming the first column contains protein identifiers
common_proteins <- intersect(data[[1]], data3[[1]])
cat("Number of common proteins:", length(common_proteins), "\n")

# Extract intensity columns (adjust these indices based on your actual data)
intensity_cols_data <- 60:74    # Columns from data
intensity_cols_data3 <- 105:134 # Columns from data3

# Subset both datasets to only include common proteins
data_common <- data[data[[1]] %in% common_proteins, ]
data3_common <- data3[data3[[1]] %in% common_proteins, ]

# Ensure the proteins are in the same order
data3_common <- data3_common[match(data_common[[1]], data3_common[[1]]), ]

# Verify they have the same number of rows and same protein order
cat("Common data dimensions:", dim(data_common), "\n")
cat("Common data3 dimensions:", dim(data3_common), "\n")
cat("Proteins match:", identical(data_common[[1]], data3_common[[1]]), "\n")

# Extract intensity matrices
intensity_data <- as.matrix(data_common[, intensity_cols_data])
intensity_data3 <- as.matrix(data3_common[, intensity_cols_data3])

# Combine intensities
combined_intensity <- cbind(intensity_data, intensity_data3)

# Create sample names
sample_names <- c(
  paste0("Cell_", colnames(intensity_data)),
  paste0("EV_", colnames(intensity_data3))
)
colnames(combined_intensity) <- sample_names

# Function to find gene symbol column
find_gene_symbol_column <- function(df) {
  possible_names <- c("Gene.Symbol", "Gene Symbol", "Gene_Symbol", "gene.symbol", 
                     "gene symbol", "gene_symbol", "Gene", "gene")
  for (name in possible_names) {
    if (name %in% names(df)) {
      return(df[[name]])
    }
  }
  return(NA)
}

# Get gene symbols from both datasets
gene_symbol_data <- find_gene_symbol_column(data_common)
gene_symbol_data3 <- find_gene_symbol_column(data3_common)

# Prefer gene symbol from data, fall back to data3 if not available
if (all(is.na(gene_symbol_data)) && !all(is.na(gene_symbol_data3))) {
  gene_symbol_final <- gene_symbol_data3
  cat("Using gene symbols from data3\n")
} else {
  gene_symbol_final <- gene_symbol_data
  cat("Using gene symbols from data\n")
}

# Create final DGE table with protein information
dge_table <- data.frame(
  Protein_ID = data_common[[1]],
  Gene_Symbol = gene_symbol_final,
  Description = if("Description" %in% names(data_common)) data_common$Description else 
               if("Description" %in% names(data3_common)) data3_common$Description else NA,
  combined_intensity,
  stringsAsFactors = FALSE
)

# Remove rows with all NA or zero values
valid_rows <- rowSums(is.na(combined_intensity)) < ncol(combined_intensity) & 
              rowSums(combined_intensity == 0, na.rm = TRUE) < ncol(combined_intensity)

dge_table <- dge_table[valid_rows, ]

cat("Final DGE table dimensions:", dim(dge_table), "\n")
cat("Sample names:", colnames(dge_table)[4:ncol(dge_table)], "\n")

# Check gene symbol retention
cat("\nGene symbol summary:\n")
print(table(!is.na(dge_table$Gene_Symbol)))

# Save the DGE table
write.csv(dge_table, "combined_dge_table.csv", row.names = FALSE)
cat("DGE table saved as 'combined_dge_table.csv'\n")

# Preview the table with gene symbols
cat("\nFirst few rows of DGE table (showing gene symbols):\n")
print(head(dge_table[, 1:min(8, ncol(dge_table))]))

# For DGE analysis, you can now use:
count_matrix <- as.matrix(dge_table[, 4:ncol(dge_table)])
rownames(count_matrix) <- dge_table$Protein_ID

cat("\nCount matrix ready for DESeq2/edgeR analysis with dimensions:", dim(count_matrix), "\n")
cat("Gene symbols successfully retained in the combined table!\n")

##############################################
x1<-matrix(colnames(dge_table), ncol = 1) 
x1_filtered <- x1[-(1:3), , drop = FALSE]  # drop = FALSE maintains matrix structure
x3<-(cbind(x1_filtered,x1_filtered))
write.csv(x3, "sample_names_duplicate.csv")
##############################################

# =============================================================================
# CRITICAL: CREATE design_matrix PROPERLY
# =============================================================================
cat("Creating design matrix...\n")

# Read design file
design_df <- read.csv("Design.csv", sep = ";", header = TRUE)

# Check if design file was read correctly
cat("Design file dimensions:", dim(design_df), "\n")
cat("Design file columns:", colnames(design_df), "\n")

# Set row names
rownames(design_df) <- design_df$files

# Convert to matrix
design_matrix <- as.matrix(design_df)

# Check design matrix
cat("Design matrix dimensions:", dim(design_matrix), "\n")
cat("Design matrix row names:", head(rownames(design_matrix)), "\n")

# =============================================================================
# DATA PROCESSING FOR DESeq2
# =============================================================================
cat("Preparing data for DESeq2...\n")

data <- dge_table

# Check for duplicate and missing gene names
duplicate_genes <- data$Gene_Symbol[duplicated(data$Gene_Symbol)]
cat("Number of duplicate gene names:", length(duplicate_genes), "\n")
cat("Number of NA values in Gene_Symbol:", sum(is.na(data$Gene_Symbol)), "\n")
cat("Total number of genes:", length(data$Gene_Symbol), "\n")

# Create safe row names function
create_safe_rownames <- function(gene_names) {
  safe_names <- ifelse(is.na(gene_names), 
                      paste0("NA_", seq_along(gene_names)),
                      as.character(gene_names))
  make.unique(safe_names)
}

# Create safe row names
safe_rownames <- create_safe_rownames(data$Gene_Symbol)
rownames(data) <- safe_rownames

# Remove non-intensity columns (keep only intensity data)
intensity_data_only <- data[, -c(1:3)]
cat("Intensity data dimensions:", dim(intensity_data_only), "\n")

# Clean and convert intensity data
Intensity_clean <- na.omit(intensity_data_only)
Intensity_int <- as.data.frame(lapply(Intensity_clean, function(x) {
  if(is.numeric(x)) {
    as.integer(round(x))
  } else {
    x
  }
}))

# Handle missing values
Intensity_int[is.na(Intensity_int)] <- 0

# Check final data
cat("Final Intensity_int dimensions:", dim(Intensity_int), "\n")
cat("Intensity_int column names:", head(colnames(Intensity_int)), "\n")
cat("Design matrix row names:", head(rownames(design_matrix)), "\n")

# =============================================================================
# VALIDATE SAMPLE NAMES MATCH - THIS IS WHERE design_matrix_matched IS CREATED
# =============================================================================
cat("Validating sample name matching...\n")

intensity_samples <- colnames(Intensity_int)
design_samples <- rownames(design_matrix)

cat("Intensity samples:", length(intensity_samples), "\n")
cat("Design samples:", length(design_samples), "\n")

# Find matching samples
matching_samples <- intersect(intensity_samples, design_samples)
cat("Matching samples:", length(matching_samples), "\n")

if (length(matching_samples) == 0) {
  cat("ERROR: No matching sample names found!\n")
  cat("Intensity samples:", head(intensity_samples), "\n")
  cat("Design samples:", head(design_samples), "\n")
  stop("Sample names don't match between intensity data and design matrix.")
}

# Subset to only matching samples - CREATE design_matrix_matched HERE
Intensity_int_matched <- Intensity_int[, matching_samples, drop = FALSE]
design_matrix_matched <- design_matrix[matching_samples, , drop = FALSE]

cat("After matching samples:\n")
cat("Intensity_int_matched dimensions:", dim(Intensity_int_matched), "\n")
cat("design_matrix_matched dimensions:", dim(design_matrix_matched), "\n")
cat("design_matrix_matched row names:", head(rownames(design_matrix_matched)), "\n")
cat("Intensity_int_matched column names:", head(colnames(Intensity_int_matched)), "\n")

# =============================================================================
# DESeq2 ANALYSIS
# =============================================================================
cat("Performing DESeq2 analysis...\n")

# Convert design_matrix_matched to data.frame for DESeq2
design_df_for_deseq <- as.data.frame(design_matrix_matched)
design_df_for_deseq$conditions <- as.factor(design_df_for_deseq$conditions)

# Convert intensity data to matrix
count_matrix <- as.matrix(Intensity_int_matched)

# Check for NA/infinite values
if (any(is.na(count_matrix))) {
  cat("Warning: NA values found in count matrix. Replacing with 0.\n")
  count_matrix[is.na(count_matrix)] <- 0
}
if (any(is.infinite(count_matrix))) {
  cat("Warning: Infinite values found. Replacing with max finite value.\n")
  count_matrix[is.infinite(count_matrix)] <- max(count_matrix[is.finite(count_matrix)])
}

# Create DESeqDataSet
d <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = design_df_for_deseq,
  design = ~ conditions
)

cat("DESeqDataSet created successfully. Dimensions:", dim(d), "\n")

# Estimate size factors and run DESeq2
d <- estimateSizeFactors(d, type = "poscounts")
filter <- rowMedians(counts(d), normalized = TRUE)
d <- DESeq(d)

cat("DESeq2 analysis completed successfully!\n")

# =============================================================================
# CREATE PDF FILE FOR ALL PLOTS
# =============================================================================
pdf("DGE_Analysis_Complete_Results.pdf", width = 11, height = 8.5)

# Perform variance stabilizing transformation for visualization
vsd <- vst(d, blind = FALSE)

# PCA plot using DESeq2
pca_data <- plotPCA(vsd, intgroup = "conditions", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = conditions)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = name), size = 3, max.overlaps = 20) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  ggtitle("PCA Plot of Samples") +
  theme_minimal() +
  theme(legend.position = "bottom")

print(pca_plot)

# =============================================================================
# VOLCANO PLOT FUNCTION
# =============================================================================
create_volcano_plot <- function(res, title, padj_threshold = 0.05, lfc_threshold = 1) {
  # Convert to data frame
  res_df <- as.data.frame(res)
  res_df$gene <- rownames(res_df)
  
  # Handle NA values in padj
  res_df$padj[is.na(res_df$padj)] <- 1
  
  # Add significance categories
  res_df$significance <- "Not Significant"
  res_df$significance[res_df$padj < padj_threshold & res_df$log2FoldChange > lfc_threshold] <- "Up-regulated"
  res_df$significance[res_df$padj < padj_threshold & res_df$log2FoldChange < -lfc_threshold] <- "Down-regulated"
  
  # Get top genes for labeling
  sig_genes <- res_df[res_df$significance %in% c("Up-regulated", "Down-regulated"), ]
  if (nrow(sig_genes) > 0) {
    top_genes <- head(sig_genes[order(sig_genes$padj), ], 20)
  } else {
    top_genes <- data.frame()
  }
  
  # Create volcano plot
  volcano_plot <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_hline(yintercept = -log10(padj_threshold), linetype = "dashed", color = "red") +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed", color = "red") +
    scale_color_manual(values = c("Not Significant" = "gray", 
                                 "Up-regulated" = "red", 
                                 "Down-regulated" = "blue")) +
    ggtitle(paste("Volcano Plot:", title)) +
    xlab("log2 Fold Change") +
    ylab("-log10(Adjusted p-value)") +
    theme_minimal() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5))
  
  # Add gene labels if there are significant genes
  if (nrow(top_genes) > 0) {
    volcano_plot <- volcano_plot + 
      geom_text_repel(data = top_genes, aes(label = gene), 
                     size = 3, max.overlaps = 15, box.padding = 0.5)
  }
  
  return(volcano_plot)
}

# =============================================================================
# UP/DOWN REGULATED GENE BAR PLOT FUNCTION
# =============================================================================
create_up_down_plot <- function(res, title, padj_threshold = 0.05, lfc_threshold = 1) {
  # Convert to data frame
  res_df <- as.data.frame(res)
  
  # Count significant genes
  up_regulated <- sum(res_df$padj < padj_threshold & res_df$log2FoldChange > lfc_threshold, na.rm = TRUE)
  down_regulated <- sum(res_df$padj < padj_threshold & res_df$log2FoldChange < -lfc_threshold, na.rm = TRUE)
  not_significant <- sum(!is.na(res_df$padj)) - up_regulated - down_regulated
  
  # Create data for plotting
  plot_data <- data.frame(
    Category = c("Up-regulated", "Down-regulated", "Not Significant"),
    Count = c(up_regulated, down_regulated, not_significant)
  )
  
  # Create bar plot
  up_down_plot <- ggplot(plot_data, aes(x = Category, y = Count, fill = Category)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = Count), vjust = -0.5, size = 4) +
    scale_fill_manual(values = c("Up-regulated" = "red", 
                                "Down-regulated" = "blue", 
                                "Not Significant" = "gray")) +
    ggtitle(paste("DEG Summary:", title)) +
    ylab("Number of Genes") +
    theme_minimal() +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  return(up_down_plot)
}

# =============================================================================
# PERFORM ALL COMPARISONS AND GENERATE PLOTS
# =============================================================================
cat("Performing differential expression analysis and generating plots...\n")

comparisons <- list(
  "normal" = c("Cell_24h_normal", "EV_24h_normal"),
  "H2O2" = c("Cell_24h_H2O2", "EV_24h_H2O2"),
  "heat" = c("Cell_24h_heat", "EV_24h_heat"),
  "hypoxia" = c("Cell_24h_hypoxia", "EV_24h_Hypoxia"),
  "LPS" = c("Cell_24h_LPS", "EV_24h_LPS")
)

th <- 0.01
alpha1 <- 0.01

# Create a list to store results
all_results <- list()

for (comparison_name in names(comparisons)) {
  cat("Processing:", comparison_name, "\n")
  
  contrast_vec <- c("conditions", comparisons[[comparison_name]][1], comparisons[[comparison_name]][2])
  
  # Perform the comparison
  res <- results(d, contrast = contrast_vec, 
                 pAdjustMethod = 'BH', 
                 alpha = alpha1, 
                 lfcThreshold = 0.5)
  
  # Store results
  all_results[[comparison_name]] <- res
  
  # Create and print volcano plot
  volcano_title <- paste(comparisons[[comparison_name]][1], "vs", comparisons[[comparison_name]][2])
  volcano_plot <- create_volcano_plot(res, volcano_title, padj_threshold = alpha1, lfc_threshold = 0.5)
  print(volcano_plot)
  
  # Create and print up/down regulated gene plot
  up_down_plot <- create_up_down_plot(res, volcano_title, padj_threshold = alpha1, lfc_threshold = 0.5)
  print(up_down_plot)
  
  # Add a blank page between comparisons for better readability
  plot.new()
  
  # Print summary to console
  cat("Summary for", comparison_name, ":\n")
  print(summary(res))
  cat("\n")
}

# =============================================================================
# MA PLOTS FOR EACH COMPARISON
# =============================================================================
cat("Generating MA plots...\n")

for (comparison_name in names(comparisons)) {
  res <- all_results[[comparison_name]]
  plot_title <- paste("MA Plot:", comparisons[[comparison_name]][1], "vs", comparisons[[comparison_name]][2])
  
  # Create MA plot
  plotMA(res, main = plot_title, ylim = c(-5, 5))
}

# =============================================================================
# DISPERSION PLOT
# =============================================================================
cat("Generating dispersion plot...\n")
plotDispEsts(d, main = "Dispersion Estimates")

# =============================================================================
# CLOSE PDF FILE
# =============================================================================
dev.off()

cat("All plots saved to 'DGE_Analysis_Complete_Results.pdf'\n")

# =============================================================================
# SAVE SIGNIFICANT RESULTS TO CSV FILES
# =============================================================================
cat("Saving significant results to CSV files...\n")

for (comparison_name in names(all_results)) {
  res <- all_results[[comparison_name]]
  res_df <- as.data.frame(res)
  res_df$gene <- rownames(res_df)
  
  # Filter significant results
  sig_res <- res_df[!is.na(res$padj) & res$padj < alpha1 & abs(res$log2FoldChange) > 0.5, ]
  
  if (nrow(sig_res) > 0) {
    filename <- paste0("significant_", comparison_name, ".csv")
    write.csv(sig_res, filename, row.names = FALSE)
    cat("Saved", nrow(sig_res), "significant genes for", comparison_name, "\n")
  } else {
    cat("No significant genes found for", comparison_name, "\n")
  }
}

cat("All analyses completed successfully!\n")