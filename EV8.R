#Ahsan @ UPSC

# Load libraries
library(readxl)
library(DESeq2)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(EnhancedVolcano)
library(pheatmap)
library(RColorBrewer)
library(VennDiagram)
library(gridExtra)
library(grid)

# Read the Excel file
file_path <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/Combined_protein_EV_raw data with intensities.xlsx"
data <- read_excel(file_path, sheet = "combined_protein_EV")

file_path2 <- "/home/jovyan/ahsan/Projects/BrijendraSir/data/experiment_annotation_edited_EV_sample names details.xlsx"
data2 <- read_excel(file_path2)

head(data) # View the first few rows and structure
data.frame(Number = seq_along(names(data)), Name = names(data)) # View coloumn
Intensity=(data[, 60:74]) # Select the intensity data
head(data$Gene)

duplicate_genes <- data$Gene[duplicated(data$Gene)]
cat("Number of duplicate gene names:", length(duplicate_genes), "\n")
cat("Total number of genes:", length(data$Gene), "\n\n")

# Check for missing values in Gene column
cat("Number of NA values in data$Gene:", sum(is.na(data$Gene)), "\n")
cat("Number of duplicate gene names:", sum(duplicated(data$Gene)), "\n")
cat("Total number of genes:", length(data$Gene), "\n")

# Handle both missing values and duplicates
# Convert to data frame first (tibbles don't support row names well)
Intensity <- as.data.frame(data[, 105:134])

# Create unique row names handling both NA and duplicates
create_safe_rownames <- function(gene_names) {
  # Replace NA with "NA_" followed by row number
  safe_names <- ifelse(is.na(gene_names), 
                      paste0("NA_", seq_along(gene_names)),
                      as.character(gene_names))
  
  # Make duplicates unique
  make.unique(safe_names)
}

safe_rownames <- create_safe_rownames(data$Gene)
rownames(Intensity) <- safe_rownames

# First, handle NA values and check dimensions
cat("Number of rows in Intensity:", nrow(Intensity), "\n")
cat("Number of rows in data2:", nrow(data2), "\n")

# Remove NA values from Intensity before conversion
Intensity_clean <- na.omit(Intensity)

# Convert to integers, handling potential NA issues
Intensity_int <- as.data.frame(lapply(Intensity_clean, function(x) {
  if(is.numeric(x)) {
    as.integer(round(x))  # Round first to avoid decimal issues
  } else {
    x
  }
}))

# Make sure dimensions match before setting row names
if(nrow(Intensity_int) == nrow(data2)) {
  rownames(Intensity_int) <- data2$sample_name
  colnames(Intensity_int) <- data2$sample_name
} else {
  # If dimensions don't match, use the cleaned data's row names
  rownames(Intensity_int) <- rownames(Intensity_clean)
  colnames(Intensity_int) <- data2$sample_name[1:ncol(Intensity_int)]
}

# Check results
cat("Dimensions of converted Intensity:", dim(Intensity_int), "\n")


rownames(data2) <- colnames(Intensity_int)
rownames(data2) <- colnames(Intensity_int)
Intensity_int[is.na(Intensity_int)] <- 0


print(colnames(Intensity_int))
rownames(data2)


#EV_24h: delete 24h_H2O2_1, and 24h_normal_1 points. Keep rest of them.
#EV_48h: delete 48h_normal_3, and 48h_LPS_3. keep rest of them.

#24h_H2O2_1 is at 1
#24h_normal_1 is at 13

#48h_normal_3 is at 28
#48h_LPS_3 is at 24
print('--Deleted data -------------------------------------------------------------------')
data2 <- data2[-c(1, 13, 28, 24), ]

Intensity_int <- Intensity_int[,-c(1, 13, 28, 24) ]

print(colnames(Intensity_int))

print(rownames(data2))


#quit()

print('----------------DESeq2------------------------------------------------------')
# First, identify and remove genes with all zeros
all_zeros <- rowSums(Intensity_int) == 0
cat("Removing", sum(all_zeros), "genes with all zero counts\n")
Intensity_int <- Intensity_int[!all_zeros, ]

# Create DESeqDataSet
d <- DESeqDataSetFromMatrix(countData = Intensity_int, 
                           colData = data2, 
                           design = ~ condition)
# Alternative: Use a different locfunc that handles zeros
d <- estimateSizeFactors(d, type = "poscounts")  # Uses a positive counts method
filter = rowMedians(counts(d),normalized=TRUE)

# Then run DESeq
d <- DESeq(d)

data1=getVarianceStabilizedData(d)
rdds   <- rlog(d)

# Create PCA plot with consistent formatting (no grids, outer border)
pca_data <- plotPCA(rdds, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = name), size = 3, max.overlaps = 20) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  ggtitle("PCA Plot of Protein Samples of EV") +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.background = element_rect(color = "black", size = 1.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.line = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

# Function to format gene lists
format_gene_list <- function(genes, max_per_column = 15) {
  if (length(genes) == 0) return("None")
  
  # Split into chunks for better formatting
  chunks <- split(genes, ceiling(seq_along(genes)/max_per_column))
  formatted <- sapply(chunks, function(chunk) paste(chunk, collapse = "\n"))
  return(paste(formatted, collapse = "\n\n"))
}

# Function to display Venn diagram gene lists
display_venn_gene_lists <- function(sig_genes_list, condition_names, title) {
  # Get all intersections
  intersections <- get.venn.partitions(sig_genes_list)
  
  # Create a new page for gene lists
  grid.newpage()
  grid.text(title, gp = gpar(cex = 1.5, font = 2), x = 0.5, y = 0.95)
  
  y_pos <- 0.9
  grid.text("Venn Section", gp = gpar(font = 2), x = 0.02, y = y_pos, just = "left")
  grid.text("Genes", gp = gpar(font = 2), x = 0.3, y = y_pos, just = "left")
  grid.text("Count", gp = gpar(font = 2), x = 0.8, y = y_pos, just = "left")
  y_pos <- y_pos - 0.05
  
  for (i in 1:nrow(intersections)) {
    if (intersections$..count..[i] > 0) {
      section_name <- paste(condition_names[as.logical(intersections[i, 1:4])], collapse = " & ")
      genes <- intersections$..values..[[i]]
      
      grid.text(section_name, x = 0.02, y = y_pos, just = "left")
      grid.text(format_gene_list(genes), x = 0.3, y = y_pos, just = "left")
      grid.text(as.character(intersections$..count..[i]), x = 0.8, y = y_pos, just = "left")
      
      y_pos <- y_pos - 0.15 - (length(genes) %/% 15 * 0.1)
      
      # Add separator line if space remains
      if (y_pos > 0.1) {
        grid.lines(x = c(0.02, 0.98), y = y_pos + 0.02, 
                   gp = gpar(col = "gray", lty = 2))
      }
    }
  }
  
  # Return intersections for saving to CSV
  return(intersections)
}

# Create comprehensive PDF report
pdf("EV_Complete_Analysis_Report.pdf", width = 11, height = 8.5)

# Page 1: Title page
grid.newpage()
grid.text("COMPREHENSIVE DGE ANALYSIS REPORT\nProtein Expression in EV Samples", 
          gp = gpar(cex = 2, font = 2), x = 0.5, y = 0.7)
grid.text(paste("Generated on:", Sys.Date()), gp = gpar(cex = 1.2), x = 0.5, y = 0.5)
grid.text("Analysis by: Ahsan @ UPSC", gp = gpar(cex = 1.2), x = 0.5, y = 0.4)

# Page 2: Sample information
grid.newpage()
grid.text("SAMPLE INFORMATION", gp = gpar(cex = 1.8, font = 2), x = 0.5, y = 0.9)
grid.text(paste("Total samples:", nrow(data2)), gp = gpar(cex = 1.2), x = 0.1, y = 0.7, just = "left")
grid.text(paste("Conditions:", paste(unique(data2$condition), collapse = ", ")), 
          gp = gpar(cex = 1.2), x = 0.1, y = 0.6, just = "left")
grid.text(paste("Total genes:", nrow(Intensity_int)), gp = gpar(cex = 1.2), x = 0.1, y = 0.5, just = "left")

# Page 3: PCA plot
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

# Function to get significant genes
get_sig_genes <- function(res, padj_threshold = 0.01, lfc_threshold = 0.5) {
  sig_genes <- rownames(res)[which(res$padj < padj_threshold & abs(res$log2FoldChange) > lfc_threshold)]
  return(sig_genes)
}

# Perform all comparisons for 24h
cat("Performing 24h differential expression analysis...\n")
comparisons_24h <- list(
  "24h_H2O2_vs_normal" = c("24h_H2O2", "24h_normal"),
  "24h_LPS_vs_normal" = c("24h_LPS", "24h_normal"),
  "24h_heat_vs_normal" = c("24h_heat", "24h_normal"),
  "24h_hypoxia_vs_normal" = c("24h_Hypoxia", "24h_normal")
)

results_list_24h <- list()
degs_summary_24h <- data.frame()
sig_genes_list_24h <- list()

for (comp_name in names(comparisons_24h)) {
  comp <- comparisons_24h[[comp_name]]
  cat("Processing:", comp_name, "\n")
  
  res <- results(d, contrast = c("condition", comp[1], comp[2]), 
                pAdjustMethod = 'BH', alpha = 0.01, lfcThreshold = 0.5, filter = filter)
  
  results_list_24h[[comp_name]] <- res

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
  
  degs_summary_24h <- rbind(degs_summary_24h, data.frame(
    Comparison = comp_name,
    Upregulated = degs_up,
    Downregulated = degs_down,
    Total = degs_up + degs_down
  ))
  
  # Store significant genes
  sig_genes_list_24h[[comp_name]] <- get_sig_genes(res)
}

# Pages 4-7: Volcano plots for 24h
for (comp_name in names(comparisons_24h)) {
  res <- results_list_24h[[comp_name]]
  volcano_plot <- create_volcano_plot(res, gsub("_", " ", comp_name))
  print(volcano_plot)
}

# Perform all comparisons for 48h
cat("Performing 48h differential expression analysis...\n")
comparisons_48h <- list(
  "48h_H2O2_vs_normal" = c("48h_H2O2", "48h_normal"),
  "48h_LPS_vs_normal" = c("48h_LPS", "48h_normal"),
  "48h_heat_vs_normal" = c("48h_heat", "48h_normal"),
  "48h_hypoxia_vs_normal" = c("48h_Hypoxia", "48h_normal")
)

results_list_48h <- list()
degs_summary_48h <- data.frame()
sig_genes_list_48h <- list()

for (comp_name in names(comparisons_48h)) {
  comp <- comparisons_48h[[comp_name]]
  cat("Processing:", comp_name, "\n")
  
  res <- results(d, contrast = c("condition", comp[1], comp[2]), 
                pAdjustMethod = 'BH', alpha = 0.01, lfcThreshold = 0.5, filter = filter)
  
  results_list_48h[[comp_name]] <- res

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
  
  degs_summary_48h <- rbind(degs_summary_48h, data.frame(
    Comparison = comp_name,
    Upregulated = degs_up,
    Downregulated = degs_down,
    Total = degs_up + degs_down
  ))
  
  # Store significant genes
  sig_genes_list_48h[[comp_name]] <- get_sig_genes(res)
}

# Pages 8-11: Volcano plots for 48h
for (comp_name in names(comparisons_48h)) {
  res <- results_list_48h[[comp_name]]
  volcano_plot <- create_volcano_plot(res, gsub("_", " ", comp_name))
  print(volcano_plot)
}

# ==============================================================================
# EXTRACT NON-REDUNDANT DEGs FOR GO ENRICHMENT ANALYSIS (SEPARATE FOR 24h AND 48h)
# ==============================================================================

cat("Extracting non-redundant DEGs for GO enrichment analysis...\n")

# Get non-redundant gene lists for each time point
non_redundant_degs_24h <- unique(unlist(sig_genes_list_24h))
non_redundant_degs_48h <- unique(unlist(sig_genes_list_48h))

# Save non-redundant DEGs for GO analysis (separate files)
write.table(non_redundant_degs_24h, 
            file = "non_redundant_DEGs_24h_for_GO_analysis.txt", 
            row.names = FALSE, 
            col.names = FALSE, 
            quote = FALSE)

write.table(non_redundant_degs_48h, 
            file = "non_redundant_DEGs_48h_for_GO_analysis.txt", 
            row.names = FALSE, 
            col.names = FALSE, 
            quote = FALSE)

# Also save combined list for reference
non_redundant_degs_combined <- unique(c(non_redundant_degs_24h, non_redundant_degs_48h))
write.table(non_redundant_degs_combined, 
            file = "non_redundant_DEGs_combined_for_GO_analysis.txt", 
            row.names = FALSE, 
            col.names = FALSE, 
            quote = FALSE)

# Save detailed information for reference
all_degs_info <- data.frame()
for (comp_name in names(sig_genes_list_24h)) {
  genes <- sig_genes_list_24h[[comp_name]]
  if (length(genes) > 0) {
    all_degs_info <- rbind(all_degs_info, 
                          data.frame(GeneID = genes, 
                                    Comparison = comp_name,
                                    TimePoint = "24h"))
  }
}

for (comp_name in names(sig_genes_list_48h)) {
  genes <- sig_genes_list_48h[[comp_name]]
  if (length(genes) > 0) {
    all_degs_info <- rbind(all_degs_info, 
                          data.frame(GeneID = genes, 
                                    Comparison = comp_name,
                                    TimePoint = "48h"))
  }
}

write.csv(all_degs_info, "DEGs_detailed_information.csv", row.names = FALSE)

cat("Saved non-redundant DEGs for GO analysis:\n")
cat("- 24h DEGs:", length(non_redundant_degs_24h), "genes (non_redundant_DEGs_24h_for_GO_analysis.txt)\n")
cat("- 48h DEGs:", length(non_redundant_degs_48h), "genes (non_redundant_DEGs_48h_for_GO_analysis.txt)\n")
cat("- Combined:", length(non_redundant_degs_combined), "genes (non_redundant_DEGs_combined_for_GO_analysis.txt)\n")
cat("Saved detailed DEG information for", nrow(all_degs_info), "genes\n")

# ==============================================================================
# CONTINUE WITH VISUALIZATIONS
# ==============================================================================

# Page 12: Venn Diagram for 24h comparisons
grid.newpage()
pushViewport(viewport(width = 0.9, height = 0.9))
venn_plot_24h <- venn.diagram(
  x = list(
    H2O2 = sig_genes_list_24h[["24h_H2O2_vs_normal"]],
    LPS = sig_genes_list_24h[["24h_LPS_vs_normal"]],
    Heat = sig_genes_list_24h[["24h_heat_vs_normal"]],
    Hypoxia = sig_genes_list_24h[["24h_hypoxia_vs_normal"]]
  ),
  filename = NULL,
  category.names = c("H2O2", "LPS", "Heat", "Hypoxia"),
  fill = c("red", "blue", "green", "orange"),
  alpha = 0.5,
  cat.cex = 1.2,
  cex = 1.2,
  main = "Venn Diagram of DEGs (24h vs Normal)",
  main.cex = 1.5
)
grid.draw(venn_plot_24h)
popViewport()

# Page 13: Gene lists from 24h Venn diagram
intersections_24h <- display_venn_gene_lists(
  list(
    H2O2 = sig_genes_list_24h[["24h_H2O2_vs_normal"]],
    LPS = sig_genes_list_24h[["24h_LPS_vs_normal"]],
    Heat = sig_genes_list_24h[["24h_heat_vs_normal"]],
    Hypoxia = sig_genes_list_24h[["24h_hypoxia_vs_normal"]]
  ),
  c("H2O2", "LPS", "Heat", "Hypoxia"),
  "Gene Lists from 24h Venn Diagram Sections"
)

# Page 14: Venn Diagram for 48h comparisons
grid.newpage()
pushViewport(viewport(width = 0.9, height = 0.9))
venn_plot_48h <- venn.diagram(
  x = list(
    H2O2 = sig_genes_list_48h[["48h_H2O2_vs_normal"]],
    LPS = sig_genes_list_48h[["48h_LPS_vs_normal"]],
    Heat = sig_genes_list_48h[["48h_heat_vs_normal"]],
    Hypoxia = sig_genes_list_48h[["48h_hypoxia_vs_normal"]]
  ),
  filename = NULL,
  category.names = c("H2O2", "LPS", "Heat", "Hypoxia"),
  fill = c("red", "blue", "green", "orange"),
  alpha = 0.5,
  cat.cex = 1.2,
  cex = 1.2,
  main = "Venn Diagram of DEGs (48h vs Normal)",
  main.cex = 1.5
)
grid.draw(venn_plot_48h)
popViewport()

# Page 15: Gene lists from 48h Venn diagram
intersections_48h <- display_venn_gene_lists(
  list(
    H2O2 = sig_genes_list_48h[["48h_H2O2_vs_normal"]],
    LPS = sig_genes_list_48h[["48h_LPS_vs_normal"]],
    Heat = sig_genes_list_48h[["48h_heat_vs_normal"]],
    Hypoxia = sig_genes_list_48h[["48h_hypoxia_vs_normal"]]
  ),
  c("H2O2", "LPS", "Heat", "Hypoxia"),
  "Gene Lists from 48h Venn Diagram Sections"
)

# Page 16: Heatmap of all significant genes for 24h
all_sig_genes_24h <- unique(unlist(sig_genes_list_24h))

if (length(all_sig_genes_24h) > 0) {
  norm_counts <- counts(d, normalized = TRUE)
  sig_norm_counts_24h <- norm_counts[rownames(norm_counts) %in% all_sig_genes_24h, ]
  
  if (nrow(sig_norm_counts_24h) > 1) {
    sig_norm_counts_z_24h <- t(scale(t(sig_norm_counts_24h)))
    
    annotation_col <- data.frame(
      Condition = data2$condition,
      row.names = data2$sample_name
    )
    
    colors <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)
    
    grid.newpage()
    pheatmap(sig_norm_counts_z_24h,
             main = "Heatmap of All 24h Differentially Expressed Genes\n(Z-score normalized expression)",
             annotation_col = annotation_col,
             show_rownames = TRUE,
             fontsize_row = 6,
             fontsize_col = 8,
             clustering_method = "complete",
             clustering_distance_rows = "euclidean",
             clustering_distance_cols = "euclidean",
             color = colors,
             border_color = NA)
  } else {
    grid.newpage()
    grid.text("Insufficient significant genes for 24h heatmap", gp = gpar(cex = 1.2))
  }
} else {
  grid.newpage()
  grid.text("No significant differentially expressed genes found for 24h", gp = gpar(cex = 1.2))
}

# Page 17: Heatmap of all significant genes for 48h
all_sig_genes_48h <- unique(unlist(sig_genes_list_48h))

if (length(all_sig_genes_48h) > 0) {
  norm_counts <- counts(d, normalized = TRUE)
  sig_norm_counts_48h <- norm_counts[rownames(norm_counts) %in% all_sig_genes_48h, ]
  
  if (nrow(sig_norm_counts_48h) > 1) {
    sig_norm_counts_z_48h <- t(scale(t(sig_norm_counts_48h)))
    
    annotation_col <- data.frame(
      Condition = data2$condition,
      row.names = data2$sample_name
    )
    
    colors <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)
    
    grid.newpage()
    pheatmap(sig_norm_counts_z_48h,
             main = "Heatmap of All 48h Differentially Expressed Genes\n(Z-score normalized expression)",
             annotation_col = annotation_col,
             show_rownames = TRUE,
             fontsize_row = 6,
             fontsize_col = 8,
             clustering_method = "complete",
             clustering_distance_rows = "euclidean",
             clustering_distance_cols = "euclidean",
             color = colors,
             border_color = NA)
  } else {
    grid.newpage()
    grid.text("Insufficient significant genes for 48h heatmap", gp = gpar(cex = 1.2))
  }
} else {
  grid.newpage()
  grid.text("No significant differentially expressed genes found for 48h", gp = gpar(cex = 1.2))
}

# Page 18: DEG summary table for 24h
grid.newpage()
grid.text("24h DIFFERENTIALLY EXPRESSED GENES SUMMARY", gp = gpar(cex = 1.5, font = 2), x = 0.5, y = 0.9)

create_summary_table <- function(degs_summary, y_start = 0.8) {
  table_height <- 0.7
  table_width <- 0.8
  cell_width <- table_width / 4
  cell_height <- table_height / (nrow(degs_summary) + 1)
  
  # Draw table headers
  grid.rect(0.1, y_start - cell_height, cell_width, cell_height, 
            gp = gpar(fill = "lightblue", col = NA))
  grid.text("Comparison", 0.1 + cell_width/2, y_start - cell_height/2, 
            gp = gpar(fontface = "bold"))
  
  grid.rect(0.1 + cell_width, y_start - cell_height, cell_width, cell_height, 
            gp = gpar(fill = "lightblue", col = NA))
  grid.text("Up", 0.1 + 1.5*cell_width, y_start - cell_height/2, 
            gp = gpar(fontface = "bold"))
  
  grid.rect(0.1 + 2*cell_width, y_start - cell_height, cell_width, cell_height, 
            gp = gpar(fill = "lightblue", col = NA))
  grid.text("Down", 0.1 + 2.5*cell_width, y_start - cell_height/2, 
            gp = gpar(fontface = "bold"))
  
  grid.rect(0.1 + 3*cell_width, y_start - cell_height, cell_width, cell_height, 
            gp = gpar(fill = "lightblue", col = NA))
  grid.text("Total", 0.1 + 3.5*cell_width, y_start - cell_height/2, 
            gp = gpar(fontface = "bold"))
  
  # Draw table content
  for (i in 1:nrow(degs_summary)) {
    y_pos <- y_start - (i + 1) * cell_height
    
    grid.rect(0.1, y_pos, cell_width, cell_height, 
              gp = gpar(fill = ifelse(i %% 2 == 0, "white", "lightgray"), col = NA))
    grid.text(degs_summary$Comparison[i], 0.1 + cell_width/2, y_pos + cell_height/2)
    
    grid.rect(0.1 + cell_width, y_pos, cell_width, cell_height, 
              gp = gpar(fill = ifelse(i %% 2 == 0, "white", "lightgray"), col = NA))
    grid.text(degs_summary$Upregulated[i], 0.1 + 1.5*cell_width, y_pos + cell_height/2)
    
    grid.rect(0.1 + 2*cell_width, y_pos, cell_width, cell_height, 
              gp = gpar(fill = ifelse(i %% 2 == 0, "white", "lightgray"), col = NA))
    grid.text(degs_summary$Downregulated[i], 0.1 + 2.5*cell_width, y_pos + cell_height/2)
    
    grid.rect(0.1 + 3*cell_width, y_pos, cell_width, cell_height, 
              gp = gpar(fill = ifelse(i %% 2 == 0, "white", "lightgray"), col = NA))
    grid.text(degs_summary$Total[i], 0.1 + 3.5*cell_width, y_pos + cell_height/2)
  }
  
  # Add outer border to the table
  grid.rect(0.1, y_start - table_height, table_width, table_height, 
            gp = gpar(fill = NA, col = "black", lwd = 1.5))
}

create_summary_table(degs_summary_24h)

# Page 19: DEG summary table for 48h
grid.newpage()
grid.text("48h DIFFERENTIALLY EXPRESSED GENES SUMMARY", gp = gpar(cex = 1.5, font = 2), x = 0.5, y = 0.9)
create_summary_table(degs_summary_48h)

# Page 20: Barplot of DEG counts for 24h (without grids)
par(mar = c(6, 6, 6, 6))
groups_24h <- c("H2O2", "LPS", "Heat", "Hypoxia")
up_counts_24h <- degs_summary_24h$Upregulated
down_counts_24h <- degs_summary_24h$Downregulated

barplot_data_24h <- rbind(up_counts_24h, down_counts_24h)
colnames(barplot_data_24h) <- groups_24h

barplot(barplot_data_24h, 
        beside = TRUE, 
        col = c("red3", "blue3"),
        names.arg = groups_24h,
        main = "24h Differentially Expressed Genes by Condition",
        xlab = "Comparisons vs Normal",
        ylab = "Number of DEGs",
        ylim = c(0, max(barplot_data_24h) * 1.2),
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
box(which = "plot", lwd = 2)

# Page 21: Barplot of DEG counts for 48h (without grids)
par(mar = c(6, 6, 6, 6))
groups_48h <- c("H2O2", "LPS", "Heat", "Hypoxia")
up_counts_48h <- degs_summary_48h$Upregulated
down_counts_48h <- degs_summary_48h$Downregulated

barplot_data_48h <- rbind(up_counts_48h, down_counts_48h)
colnames(barplot_data_48h) <- groups_48h

barplot(barplot_data_48h, 
        beside = TRUE, 
        col = c("red3", "blue3"),
        names.arg = groups_48h,
        main = "48h Differentially Expressed Genes by Condition",
        xlab = "Comparisons vs Normal",
        ylab = "Number of DEGs",
        ylim = c(0, max(barplot_data_48h) * 1.2),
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
box(which = "plot", lwd = 2)

# Page 22: Session information
grid.newpage()
grid.text("SESSION INFORMATION", gp = gpar(cex = 1.5, font = 2), x = 0.5, y = 0.9)
grid.text(paste("R version:", R.version$version.string), gp = gpar(cex = 1.2), x = 0.1, y = 0.7, just = "left")
grid.text(paste("Platform:", R.version$platform), gp = gpar(cex = 1.2), x = 0.1, y = 0.6, just = "left")
grid.text(paste("Date:", date()), gp = gpar(cex = 1.2), x = 0.1, y = 0.5, just = "left")
grid.text("Packages used:", gp = gpar(cex = 1.2), x = 0.1, y = 0.4, just = "left")

y_pos <- 0.35
for (pkg in c("DESeq2", "edgeR", "ggplot2", "EnhancedVolcano", "pheatmap", "VennDiagram")) {
  grid.text(paste("-", pkg, packageVersion(pkg)), gp = gpar(cex = 1.1), x = 0.15, y = y_pos, just = "left")
  y_pos <- y_pos - 0.05
}

# Close PDF
dev.off()

# Save individual results
cat("Saving individual results...\n")
write.csv(degs_summary_24h, "EV_24h_DEG_Summary.csv", row.names = FALSE)
write.csv(degs_summary_48h, "EV_48h_DEG_Summary.csv", row.names = FALSE)

# Save gene lists
for (comp_name in names(comparisons_24h)) {
  genes <- sig_genes_list_24h[[comp_name]]
  write.table(genes, paste0("EV_24h_", comp_name, "_genes.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
}

for (comp_name in names(comparisons_48h)) {
  genes <- sig_genes_list_48h[[comp_name]]
  write.table(genes, paste0("EV_48h_", comp_name, "_genes.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
}

# Save Venn diagram gene lists to CSV files
cat("Saving Venn diagram gene lists...\n")
save_venn_intersections <- function(intersections, time_point) {
  for (i in 1:nrow(intersections)) {
    if (intersections$..count..[i] > 0) {
      section_name <- paste(c("H2O2", "LPS", "Heat", "Hypoxia")[as.logical(intersections[i, 1:4])], collapse = "_")
      genes <- intersections$..values..[[i]]
      
      # Create data frame with gene names
      gene_df <- data.frame(Gene = genes)
      
      # Save to CSV
      write.csv(gene_df, 
                paste0("EV_", time_point, "_Venn_", section_name, "_genes.csv"), 
                row.names = FALSE)
    }
  }
  
  # Save complete intersection information
  intersections_simple <- data.frame(
    Section = apply(intersections[, 1:4], 1, function(x) {
      paste(c("H2O2", "LPS", "Heat", "Hypoxia")[as.logical(x)], collapse = " & ")
    }),
    Gene_Count = intersections$..count..,
    Genes = sapply(intersections$..values.., function(x) {
      if(length(x) > 0) paste(x, collapse = "; ") else "None"
    })
  )
  
  write.csv(intersections_simple, 
            paste0("EV_", time_point, "_Venn_Complete_Intersections.csv"), 
            row.names = FALSE)
}

save_venn_intersections(intersections_24h, "24h")
save_venn_intersections(intersections_48h, "48h")

cat("Analysis complete!\n")
cat("Comprehensive report: EV_Complete_Analysis_Report.pdf\n")
cat("Non-redundant DEGs for GO analysis:\n")
cat("- 24h: non_redundant_DEGs_24h_for_GO_analysis.txt\n")
cat("- 48h: non_redundant_DEGs_48h_for_GO_analysis.txt\n")
cat("- Combined: non_redundant_DEGs_combined_for_GO_analysis.txt\n")
cat("Detailed DEG information: DEGs_detailed_information.csv\n")
cat("Venn diagram gene lists saved as CSV files\n")
cat("Individual gene lists saved as text files\n")

# Print summary
cat("\n=== 24h ANALYSIS SUMMARY ===\n")
print(degs_summary_24h)
cat("\n=== 48h ANALYSIS SUMMARY ===\n")
print(degs_summary_48h)
cat("\n=== GO ANALYSIS SUMMARY ===\n")
cat("24h non-redundant DEGs:", length(non_redundant_degs_24h), "\n")
cat("48h non-redundant DEGs:", length(non_redundant_degs_48h), "\n")
cat("Combined non-redundant DEGs:", length(non_redundant_degs_combined), "\n")
cat("24h unique DEGs:", length(non_redundant_degs_24h), "\n")
cat("48h unique DEGs:", length(non_redundant_degs_48h), "\n")
cat("Overlap between 24h and 48h:", length(intersect(non_redundant_degs_24h, non_redundant_degs_48h)), "\n")