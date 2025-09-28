#!/usr/bin/env Rscript

# KEGG Orthology Enrichment Analysis Script
# Usage: Rscript ko_enrichment.R gene_list.txt

# Install required packages if not already installed
if (!require("clusterProfiler")) {
  if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("clusterProfiler")
}

if (!require("org.Rn.eg.db")) {
  BiocManager::install("org.Rn.eg.db")
}

if (!require("enrichplot")) {
  BiocManager::install("enrichplot")
}

if (!require("ggplot2")) {
  install.packages("ggplot2")
}

if (!require("DOSE")) {
  BiocManager::install("DOSE")
}

# Load libraries
library(clusterProfiler)
library(org.Rn.eg.db)
library(enrichplot)
library(ggplot2)
library(DOSE)

# Function to read gene list from file
read_gene_list <- function(filename) {
  # Read the file
  genes <- readLines(filename)
  
  # Remove empty lines and trim whitespace
  genes <- trimws(genes)
  genes <- genes[genes != ""]
  
  # Remove NA entries (like "NA_324", "NA_333", "NA_1234")
  genes <- genes[!grepl("^NA_", genes)]
  
  return(genes)
}

# Function to perform KO enrichment analysis
perform_ko_enrichment <- function(gene_list, output_prefix = "ko_enrichment") {
  
  # Convert gene symbols to Entrez IDs
  # Note: Using rat database (org.Rn.eg.db) based on gene naming convention
  gene_entrez <- bitr(gene_list, 
                      fromType = "SYMBOL", 
                      toType = "ENTREZID", 
                      OrgDb = "org.Rn.eg.db")
  
  cat("Gene conversion results:\n")
  cat("Original genes:", length(gene_list), "\n")
  cat("Successfully converted:", nrow(gene_entrez), "\n")
  
  if (nrow(gene_entrez) == 0) {
    stop("No genes could be converted to Entrez IDs. Please check your gene symbols.")
  }
  
  # Perform KEGG enrichment analysis
  kegg_enrich <- enrichKEGG(
    gene = gene_entrez$ENTREZID,
    organism = "rno",  # Rat organism code
    keyType = "kegg",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2
  )
  
  # Save results
  results_dir <- paste0(output_prefix, "_results")
  if (!dir.exists(results_dir)) {
    dir.create(results_dir)
  }
  
  # Write enrichment results to file
  if (!is.null(kegg_enrich) && nrow(kegg_enrich) > 0) {
    write.csv(as.data.frame(kegg_enrich), 
              file = paste0(results_dir, "/", output_prefix, "_kegg_results.csv"))
    
    # Create visualizations
    tryCatch({
      # Dot plot
      p1 <- dotplot(kegg_enrich, showCategory = 20) + 
        ggtitle("KEGG Pathway Enrichment")
      ggsave(paste0(results_dir, "/", output_prefix, "_dotplot.png"), 
             p1, width = 10, height = 8, dpi = 300)
      
      # Bar plot
      p2 <- barplot(kegg_enrich, showCategory = 20) + 
        ggtitle("KEGG Pathway Enrichment")
      ggsave(paste0(results_dir, "/", output_prefix, "_barplot.png"), 
             p2, width = 10, height = 8, dpi = 300)
      
      # Enrichment map (if enough categories)
      if (nrow(kegg_enrich) >= 5) {
        p3 <- emapplot(pairwise_termsim(kegg_enrich), showCategory = 20)
        ggsave(paste0(results_dir, "/", output_prefix, "_enrichment_map.png"), 
               p3, width = 12, height = 10, dpi = 300)
      }
    }, error = function(e) {
      cat("Warning: Some visualizations could not be created:", e$message, "\n")
    })
    
    # Print summary
    cat("\n=== KEGG Enrichment Analysis Results ===\n")
    cat("Significant pathways found:", nrow(kegg_enrich), "\n")
    cat("\nTop 10 enriched pathways:\n")
    print(head(kegg_enrich, 10))
    
  } else {
    cat("No significant KEGG pathways found.\n")
  }
  
  # Also try GO enrichment analysis
  go_enrich <- enrichGO(
    gene = gene_entrez$ENTREZID,
    OrgDb = org.Rn.eg.db,
    keyType = "ENTREZID",
    ont = "BP",  # Biological Process
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2,
    readable = TRUE
  )
  
  if (!is.null(go_enrich) && nrow(go_enrich) > 0) {
    write.csv(as.data.frame(go_enrich), 
              file = paste0(results_dir, "/", output_prefix, "_go_results.csv"))
    
    cat("\n=== GO Enrichment Analysis Results ===\n")
    cat("Significant GO terms found:", nrow(go_enrich), "\n")
    cat("\nTop 10 enriched GO terms:\n")
    print(head(go_enrich, 10))
  }
  
  return(list(kegg = kegg_enrich, go = go_enrich))
}

# Main execution
main <- function() {
  # Get command line arguments
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) < 1) {
    stop("Usage: Rscript ko_enrichment.R <gene_list_file> [output_prefix]")
  }
  
  input_file <- args[1]
  output_prefix <- ifelse(length(args) > 1, args[2], "ko_enrichment")
  
  # Check if file exists
  if (!file.exists(input_file)) {
    stop("File not found: ", input_file)
  }
  
  cat("Reading gene list from:", input_file, "\n")
  
  # Read gene list
  gene_list <- read_gene_list(input_file)
  
  cat("Genes loaded:", length(gene_list), "\n")
  cat("First few genes:", paste(head(gene_list), collapse = ", "), "\n")
  
  # Perform enrichment analysis
  results <- perform_ko_enrichment(gene_list, output_prefix)
  
  cat("\nAnalysis complete! Results saved in:", paste0(output_prefix, "_results"), "\n")
}

# Run the script
main()
