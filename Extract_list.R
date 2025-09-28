# Load required library
library(dplyr)

# Read the data
args                  = commandArgs(TRUE)
data <- read.csv(args[1])

# Define significance thresholds (adjust as needed)
log2FC_threshold <- 1.0  # Absolute log2FoldChange threshold
pvalue_threshold <- 0.05  # p-value threshold
padj_threshold <- 0.05   # Adjusted p-value threshold

# Filter for significant genes
significant_genes <- data %>%
  filter(
    !is.na(log2FoldChange) & 
    abs(log2FoldChange) >= log2FC_threshold &
    (pvalue < pvalue_threshold | padj < padj_threshold)
  )

# Alternative: If you want to be more lenient with NA values
# significant_genes <- data %>%
#   filter(
#     abs(log2FoldChange) >= log2FC_threshold &
#     (pvalue < pvalue_threshold | padj < padj_threshold | 
#      is.na(pvalue) | is.na(padj))
#   )

# Extract just the gene names as a column
significant_gene_list <- significant_genes$gene

# Print the results
cat("Number of significant genes:", length(significant_gene_list), "\n")
cat("\nSignificant genes:\n")
#print(significant_gene_list)

# Save to a file if needed

temp22=paste(args[1],'txt', sep='.')
write.table(significant_gene_list, 
            temp22, 
            row.names = FALSE, 
            col.names = FALSE, 
            quote = FALSE)

# Optional: Create a data frame with the gene list
significant_genes_df <- data.frame(Gene = significant_gene_list)
#print(significant_genes_df)
