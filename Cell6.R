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
library(VennDiagram)

# Set seed for reproducibility
set.seed(123)

# Read the Excel files
cat("Reading data files...\n")
file_path <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/Combined_protein_Cells_raw data with intensities.xlsx"
file_path2 <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/experiment_annotation_cell_sample names.xlsx"

data <- read_excel(file_path, sheet = "combined_protein_cell")
data2 <- read_excel(file_path2)

# Data preprocessing
cat("Preprocessing data...\n")
head(data)
cat("\nColumn structure:\n")
data.frame(Number = seq_along(names(data)), Name = names(data))

# Select intensity data
Intensity <- as.data.frame(data[, 60:74])

# Check for duplicate and missing gene names
duplicate_genes <- data$Gene[duplicated(data$Gene)]
cat("Number of duplicate gene names:", length(duplicate_genes), "\n")
cat("Number of NA values in data$Gene:", sum(is.na(data$Gene)), "\n")
cat("Total number of genes:", length(data$Gene), "\n")

# Create safe row names
create_safe_rownames <- function(gene_names) {
  safe_names <- ifelse(is.na(gene_names), 
                      paste0("NA_", seq_along(gene_names)),
                      as.character(gene_names))
  make.unique(safe_names)
}

safe_rownames <- create_safe_rownames(data$Gene)
rownames(Intensity) <- safe_rownames

# Clean and convert intensity data
Intensity_clean <- na.omit(Intensity)
Intensity_int <- as.data.frame(lapply(Intensity_clean, function(x) {
  if(is.numeric(x)) {
    as.integer(round(x))
  } else {
    x
  }
}))

# Handle missing values
Intensity_int[is.na(Intensity_int)] <- 0

# Set row and column names
if(nrow(Intensity_int) == nrow(data2)) {
  rownames(Intensity_int) <- data2$sample_name
  colnames(Intensity_int) <- data2$sample_name
} else {
  rownames(Intensity_int) <- rownames(Intensity_clean)
  colnames(Intensity_int) <- data2$sample_name[1:ncol(Intensity_int)]
}

rownames(data2) <- colnames(Intensity_int)

# DESeq2 analysis
cat("Performing DESeq2 analysis...\n")
d <- DESeqDataSetFromMatrix(countData = Intensity_int, colData = data2, design = ~ condition)
filter <- rowMedians(counts(d), normalized = TRUE)
d <- DESeq(d)
data1 <- getVarianceStabilizedData(d)
rdds <- rlog(d)

# Create comprehensive PDF report
cat("Generating PDF report...\n")
pdf("Cell_Complete_Analysis_Report.pdf", width = 11, height = 8.5)

# Page 1: Title page
par(mar = c(0, 0, 0, 0))
plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
text(1, 1, "COMPREHENSIVE DGE ANALYSIS REPORT\nProtein Expression in Cell Lines", 
     cex = 2, font = 2)
text(1, 0.8, paste("Generated on:", Sys.Date()), cex = 1.2)
text(1, 0.6, "Analysis by: Ahsan @ UPSC", cex = 1.2)

# Page 2: Sample information
par(mar = c(0, 0, 0, 0))
plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
text(1, 1, "SAMPLE INFORMATION", cex = 1.8, font = 2)
text(1, 0.8, paste("Total samples:", nrow(data2)), cex = 1.2, pos = 4)
text(1, 0.7, paste("Conditions:", paste(unique(data2$condition), collapse = ", ")), cex = 1.2, pos = 4)
text(1, 0.6, paste("Total genes:", nrow(Intensity_int)), cex = 1.2, pos = 4)

# Page 3: PCA plot (Modified with no grids and outer border)
pca_data <- plotPCA(rdds, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = name), size = 3, max.overlaps = 20) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  ggtitle("PCA Plot of Protein Samples of Cell") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  )

print(pca_plot)

# Function to create volcano plots (without grids)
create_volcano_plot <- function(res, title, padj_threshold = 0.01, lfc_threshold = 0.5) {
  EnhancedVolcano(res,
                  lab = rownames(res),
                  x = 'log2FoldChange',
                  y = 'padj',
                  title = title,
                  subtitle = paste('DEGs: padj <', padj_threshold, '& |log2FC| >', lfc_threshold),
                  pCutoff = padj_threshold,
                  FCcutoff = lfc_threshold,
                  pointSize = 2.0,
                  labSize = 3.0,
                  colAlpha = 0.7,
                  legendPosition = 'right',
                  drawConnectors = TRUE,
                  widthConnectors = 0.5,
                  gridlines.major = FALSE,
                  gridlines.minor = FALSE)
}

# Perform all comparisons
cat("Performing differential expression analysis...\n")
comparisons <- list(
  "24h_H2O2_vs_normal" = c("24h_H2O2", "24h_normal"),
  "24h_LPS_vs_normal" = c("24h_LPS", "24h_normal"),
  "24h_heat_vs_normal" = c("24h_heat", "24h_normal"),
  "24h_hypoxia_vs_normal" = c("24h_hypoxia", "24h_normal")
)

results_list <- list()
degs_summary <- data.frame()

for (comp_name in names(comparisons)) {
  comp <- comparisons[[comp_name]]
  cat("Processing:", comp_name, "\n")
  
  res <- results(d, contrast = c("condition", comp[1], comp[2]), 
                pAdjustMethod = 'BH', alpha = 0.01, lfcThreshold = 0.5, filter = filter)
  
  results_list[[comp_name]] <- res

  # make table
  print('##########################')
  #print(c(comp[1], comp[2]))
  name<-paste0(as.character('Log2FC_'),as.character(comp[1]),"_", as.character(comp[2]),as.character('.csv'))
  print(name) 
  # Convert DESeq2 results to data.frame with gene names
  res_table <- as.data.frame(res[, c("log2FoldChange", "pvalue", "padj")])
  res_table$gene <- rownames(res)

  # Reorder so gene column comes first
  res_table <- res_table[, c("gene", "log2FoldChange", "pvalue", "padj")]

  # Round for readability
  res_table$log2FoldChange <- round(res_table$log2FoldChange, 3)
  res_table$pvalue <- signif(res_table$pvalue, 3)
  res_table$padj   <- signif(res_table$padj, 3)

  # Preview
  #head(res_table)
  # Export to CSV if needed
  write.csv(res_table, file = name, row.names = FALSE)

    
  print('##########################')
    
  # Count DEGs
  degs_up <- sum(res$padj < 0.01 & res$log2FoldChange > 0.5, na.rm = TRUE)
  degs_down <- sum(res$padj < 0.01 & res$log2FoldChange < -0.5, na.rm = TRUE)
  
  degs_summary <- rbind(degs_summary, data.frame(
    Comparison = comp_name,
    Upregulated = degs_up,
    Downregulated = degs_down,
    Total = degs_up + degs_down
  ))
}

# Pages 4-7: Volcano plots (without grids)
for (comp_name in names(comparisons)) {
  res <- results_list[[comp_name]]
  volcano_plot <- create_volcano_plot(res, gsub("_", " ", comp_name))
  print(volcano_plot)
}

# Page 8: DEG summary table (without grids)
par(mar = c(2, 2, 4, 2))
plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(0, 1), ylim = c(0, 1), bty = "n")
text(0.5, 0.9, "DIFFERENTIALLY EXPRESSED GENES SUMMARY", cex = 1.5, font = 2)

# Create table
table_height <- 0.7
table_width <- 0.8
cell_width <- table_width / 4
cell_height <- table_height / (nrow(degs_summary) + 1)

# Draw table headers
rect(0.1, 0.8 - cell_height, 0.1 + cell_width, 0.8, col = "lightblue", border = NA)
text(0.1 + cell_width/2, 0.8 - cell_height/2, "Comparison", font = 2)

rect(0.1 + cell_width, 0.8 - cell_height, 0.1 + 2*cell_width, 0.8, col = "lightblue", border = NA)
text(0.1 + 1.5*cell_width, 0.8 - cell_height/2, "Up", font = 2)

rect(0.1 + 2*cell_width, 0.8 - cell_height, 0.1 + 3*cell_width, 0.8, col = "lightblue", border = NA)
text(0.1 + 2.5*cell_width, 0.8 - cell_height/2, "Down", font = 2)

rect(0.1 + 3*cell_width, 0.8 - cell_height, 0.1 + 4*cell_width, 0.8, col = "lightblue", border = NA)
text(0.1 + 3.5*cell_width, 0.8 - cell_height/2, "Total", font = 2)

# Draw table content
for (i in 1:nrow(degs_summary)) {
  y_pos <- 0.8 - (i + 1) * cell_height
  
  rect(0.1, y_pos, 0.1 + cell_width, y_pos + cell_height, 
       col = ifelse(i %% 2 == 0, "white", "lightgray"), border = NA)
  text(0.1 + cell_width/2, y_pos + cell_height/2, degs_summary$Comparison[i])
  
  rect(0.1 + cell_width, y_pos, 0.1 + 2*cell_width, y_pos + cell_height, 
       col = ifelse(i %% 2 == 0, "white", "lightgray"), border = NA)
  text(0.1 + 1.5*cell_width, y_pos + cell_height/2, degs_summary$Upregulated[i])
  
  rect(0.1 + 2*cell_width, y_pos, 0.1 + 3*cell_width, y_pos + cell_height, 
       col = ifelse(i %% 2 == 0, "white", "lightgray"), border = NA)
  text(0.1 + 2.5*cell_width, y_pos + cell_height/2, degs_summary$Downregulated[i])
  
  rect(0.1 + 3*cell_width, y_pos, 0.1 + 4*cell_width, y_pos + cell_height, 
       col = ifelse(i %% 2 == 0, "white", "lightgray"), border = NA)
  text(0.1 + 3.5*cell_width, y_pos + cell_height/2, degs_summary$Total[i])
}

# Add outer border to the table
rect(0.1, 0.8 - table_height, 0.1 + table_width, 0.8, border = "black", lwd = 1.5)

# Page 9: Heatmap of all significant genes
cat("Creating heatmap...\n")
get_sig_genes <- function(res, padj_threshold = 0.01, lfc_threshold = 0.5) {
  sig_genes <- rownames(res)[which(res$padj < padj_threshold & abs(res$log2FoldChange) > lfc_threshold)]
  return(sig_genes)
}

all_sig_genes <- unique(unlist(lapply(results_list, get_sig_genes)))

if (length(all_sig_genes) > 0) {
  norm_counts <- counts(d, normalized = TRUE)
  sig_norm_counts <- norm_counts[rownames(norm_counts) %in% all_sig_genes, ]
  
  if (nrow(sig_norm_counts) > 1) {
    sig_norm_counts_z <- t(scale(t(sig_norm_counts)))
    
    annotation_col <- data.frame(
      Condition = data2$condition,
      row.names = data2$sample_name
    )
    
    # Create color palette
    colors <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)
    
    pheatmap(sig_norm_counts_z,
             main = "Heatmap of All Differentially Expressed Genes\n(Z-score normalized expression)",
             annotation_col = annotation_col,
             show_rownames = TRUE,
             fontsize_row = 6,
             fontsize_col = 8,
             clustering_method = "complete",
             clustering_distance_rows = "euclidean",
             clustering_distance_cols = "euclidean",
             color = colors,
             border_color = NA,
             display_numbers = FALSE)
  } else {
    par(mar = c(0, 0, 0, 0))
    plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
    text(1, 1, "Insufficient significant genes for heatmap", cex = 1.2)
  }
} else {
  par(mar = c(0, 0, 0, 0))
  plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "", bty = "n")
  text(1, 1, "No significant differentially expressed genes found", cex = 1.2)
}

# --- Page 10: Venn diagram of DEGs ---
cat("Creating Venn diagram...\n")

# Collect DEG sets
deg_sets <- list()
for (comp_name in names(results_list)) {
  res <- results_list[[comp_name]]
  sig_genes <- rownames(res)[which(res$padj < 0.01 & abs(res$log2FoldChange) > 0.5)]
  deg_sets[[comp_name]] <- sig_genes
}

# Simplify names for plotting
names(deg_sets) <- c("H2O2", "LPS", "Heat", "Hypoxia")

# Plot Venn
venn.plot <- venn.diagram(
  x = deg_sets,
  filename = NULL,
  fill = c("red", "blue", "green", "orange"),
  alpha = 0.5,
  cex = 1.5,
  cat.cex = 1.2,
  cat.col = c("red", "blue", "green", "orange"),
  main = "Overlap of DEGs Across Conditions",
  main.cex = 1.5
)

grid.newpage()
grid.draw(venn.plot)

# --- Page 11: Gene lists from Venn diagram ---
cat("Creating Venn diagram gene lists...\n")

# Get all intersections
intersections <- get.venn.partitions(deg_sets)

# Create a new page for gene lists
par(mar = c(1, 1, 4, 1))
plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "", 
     xlim = c(0, 1), ylim = c(0, 1), bty = "n")
title("Gene Lists from Venn Diagram Sections", cex.main = 1.5)

# Function to format gene lists
format_gene_list <- function(genes, max_per_column = 15) {
  if (length(genes) == 0) return("None")
  
  # Split into chunks for better formatting
  chunks <- split(genes, ceiling(seq_along(genes)/max_per_column))
  formatted <- sapply(chunks, function(chunk) paste(chunk, collapse = "\n"))
  return(paste(formatted, collapse = "\n\n"))
}

# Display gene lists for each intersection
y_pos <- 0.9
text(0.02, y_pos, "Venn Section", font = 2, pos = 4)
text(0.3, y_pos, "Genes", font = 2, pos = 4)
text(0.8, y_pos, "Count", font = 2, pos = 4)
y_pos <- y_pos - 0.05

for (i in 1:nrow(intersections)) {
  if (intersections$..count..[i] > 0) {
    section_name <- paste(names(deg_sets)[as.logical(intersections[i, 1:4])], collapse = " & ")
    genes <- intersections$..values..[[i]]
    
    text(0.02, y_pos, section_name, pos = 4)
    text(0.3, y_pos, format_gene_list(genes), pos = 4)
    text(0.8, y_pos, intersections$..count..[i], pos = 4)
    
    y_pos <- y_pos - 0.15 - (length(genes) %/% 15 * 0.1)
    
    # Add separator line
    if (y_pos > 0.1) {
      abline(h = y_pos + 0.02, col = "gray", lty = 2)
    }
  }
}

# Page 12: Barplot of DEG counts (without grids)
par(mar = c(6, 6, 6, 6))
groups <- c("H2O2", "LPS", "Heat", "Hypoxia")
up_counts <- degs_summary$Upregulated
down_counts <- degs_summary$Downregulated

barplot_data <- rbind(up_counts, down_counts)
colnames(barplot_data) <- groups

barplot(barplot_data, 
        beside = TRUE, 
        col = c("red3", "blue3"),
        names.arg = groups,
        main = "Differentially Expressed Genes by Condition",
        xlab = "Comparisons vs Normal",
        ylab = "Number of DEGs",
        ylim = c(0, max(barplot_data) * 1.2),
        cex.main = 1.5,
        cex.lab = 1.2,
        cex.axis = 1.1,
        axes = TRUE,
        axis.lty = 1,
        bty = "o",
        xaxs = "i",
        yaxs = "i")

legend("topright", 
       legend = c("Up-regulated", "Down-regulated"), 
       fill = c("red3", "blue3"),
       cex = 1.1)

# Add outer border
box(which = "plot", lwd = 2)

# Page 13: Session information
par(mar = c(0, 0, 0, 0))
plot(1, 1, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(0, 1), ylim = c(0, 1), bty = "n")
text(0.5, 0.9, "SESSION INFORMATION", cex = 1.5, font = 2)
text(0.1, 0.7, paste("R version:", R.version$version.string), pos = 4)
text(0.1, 0.6, paste("Platform:", R.version$platform), pos = 4)
text(0.1, 0.5, paste("Date:", date()), pos = 4)
text(0.1, 0.4, "Packages used:", pos = 4)
y_pos <- 0.3
for (pkg in c("DESeq2", "edgeR", "ggplot2", "EnhancedVolcano", "pheatmap", "VennDiagram")) {
  text(0.15, y_pos, paste("-", pkg, packageVersion(pkg)), pos = 4)
  y_pos <- y_pos - 0.05
}

# Add outer border to the page
box(which = "outer", lwd = 2)

# Close PDF
dev.off()

# Save individual results
cat("Saving individual results...\n")
write.csv(degs_summary, "Cell_DEG_Summary.csv", row.names = FALSE)

for (comp_name in names(comparisons)) {
  res <- results_list[[comp_name]]
  res_df <- as.data.frame(res)
  res_df$Gene <- rownames(res_df)
  write.csv(res_df, paste0("Cell_", comp_name, "_results.csv"), row.names = FALSE)
}

# Save detailed Venn diagram gene lists
cat("Saving detailed Venn diagram gene lists...\n")
for (i in 1:nrow(intersections)) {
  if (intersections$..count..[i] > 0) {
    section_name <- paste(names(deg_sets)[as.logical(intersections[i, 1:4])], collapse = "_")
    genes <- intersections$..values..[[i]]
    
    # Create data frame with gene names
    gene_df <- data.frame(Gene = genes)
    
    # Save to CSV
    write.csv(gene_df, 
              paste0("Cell_Venn_", section_name, "_genes.csv"), 
              row.names = FALSE)
  }
}

# Save complete intersection information (handle list columns)
cat("Saving complete intersection information...\n")
# Create a simplified version for CSV export
intersections_simple <- data.frame(
  Section = apply(intersections[, 1:4], 1, function(x) {
    paste(names(deg_sets)[as.logical(x)], collapse = " & ")
  }),
  Gene_Count = intersections$..count..,
  Genes = sapply(intersections$..values.., function(x) {
    if(length(x) > 0) paste(x, collapse = "; ") else "None"
  })
)

write.csv(intersections_simple, "Cell_Venn_Complete_Intersections.csv", row.names = FALSE)

cat("Analysis complete!\n")
cat("Main report: Cell_Complete_Analysis_Report.pdf\n")
cat("DEG summary: Cell_DEG_Summary.csv\n")
cat("Individual results: Cell_*_results.csv files\n")
cat("Venn diagram gene lists: Cell_Venn_*_genes.csv files\n")
cat("Venn intersections: Cell_Venn_Complete_Intersections.csv\n")

# Print summary
cat("\n=== ANALYSIS SUMMARY ===\n")
print(degs_summary)
cat("Total significant genes across all comparisons:", length(all_sig_genes), "\n")