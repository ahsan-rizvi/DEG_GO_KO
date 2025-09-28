# Install required packages if not already installed

# Load required libraries
library(clusterProfiler)
library(org.Mm.eg.db)
library(AnnotationDbi)
library(DOSE)
library(enrichplot)
library(ggplot2)
library(gridExtra)
library(grid)


args                  = commandArgs(TRUE)
temp                  = args[1]
temp22=paste(args[1],'pdf', sep='.')
print(temp22)


#quit()

# Read the gene list from file
#gene_list <- readLines("non_redundant_DEGs_for_GO_analysis.txt")
gene_list <- readLines(args[1]) 
print(paste("Number of genes:", length(gene_list)))

# Convert gene symbols to ENTREZ IDs
gene_ids <- bitr(gene_list, 
                 fromType = "SYMBOL", 
                 toType = "ENTREZID", 
                 OrgDb = org.Mm.eg.db)

print(paste("Successfully converted", nrow(gene_ids), "genes to ENTREZ IDs"))

# Remove any NA values
gene_ids <- na.omit(gene_ids)

# Perform GO enrichment analysis
perform_go_analysis <- function(ontology) {
    enrichGO(gene = gene_ids$ENTREZID,
             OrgDb = org.Mm.eg.db,
             keyType = "ENTREZID",
             ont = ontology,
             pAdjustMethod = "BH",
             pvalueCutoff = 0.05,
             qvalueCutoff = 0.2,
             readable = TRUE)
}

ego_bp <- perform_go_analysis("BP")
ego_mf <- perform_go_analysis("MF")
ego_cc <- perform_go_analysis("CC")

# Start PDF device
#pdf("GO_Enrichment_Analysis_Results.pdf", width = 12, height = 10)
pdf(temp22, width = 12, height = 10)


# Function to create a title page
create_title_page <- function() {
    grid::grid.newpage()
    #grid::grid.text("GO Enrichment Analysis Report", 
     #         gp = grid::gpar(fontsize = 20, fontface = "bold"), 
      #        x = 0.5, y = 0.7)
    grid::grid.text(temp22, 
              gp = grid::gpar(fontsize = 20, fontface = "bold"), 
              x = 0.5, y = 0.7)
    grid::grid.text(paste("Input genes:", length(gene_list)), 
              gp = grid::gpar(fontsize = 14), 
              x = 0.5, y = 0.6)
    grid::grid.text(paste("Mapped genes:", nrow(gene_ids)), 
              gp = grid::gpar(fontsize = 14), 
              x = 0.5, y = 0.55)
    grid::grid.text(paste("Date:", Sys.Date()), 
              gp = grid::gpar(fontsize = 12), 
              x = 0.5, y = 0.45)
}

# Create summary table
create_summary_table <- function() {
    summary_data <- data.frame(
        Ontology = c("Biological Process", "Molecular Function", "Cellular Component"),
        Significant_Terms = c(nrow(ego_bp), nrow(ego_mf), nrow(ego_cc)),
        Top_Term = c(ifelse(nrow(ego_bp) > 0, ego_bp$Description[1], "None"),
                     ifelse(nrow(ego_mf) > 0, ego_mf$Description[1], "None"),
                     ifelse(nrow(ego_cc) > 0, ego_cc$Description[1], "None"))
    )
    
    gridExtra::grid.table(summary_data, theme = gridExtra::ttheme_minimal())
}

# Function to plot GO results
plot_go_results <- function(ego, title) {
    if (nrow(ego) > 0) {
        # Bar plot
        p1 <- barplot(ego, showCategory = 15, title = paste(title, "- Bar Plot")) +
            theme(axis.text.y = element_text(size = 8))
        print(p1)
        
        # Dot plot
        p2 <- dotplot(ego, showCategory = 15, title = paste(title, "- Dot Plot")) +
            theme(axis.text.y = element_text(size = 8))
        print(p2)
        
        # Top terms table
        if (nrow(ego) > 0) {
            top_terms <- head(ego@result, 10)[, c("Description", "pvalue", "p.adjust", "Count")]
            grid::grid.newpage()
            grid::grid.text(paste("Top 10", title, "Terms"), 
                     gp = grid::gpar(fontsize = 16, fontface = "bold"), 
                     x = 0.5, y = 0.95)
            gridExtra::grid.table(top_terms, rows = NULL, theme = gridExtra::ttheme_minimal())
        }
        
        # Network plot if enough terms
        if (nrow(ego) >= 5) {
            p3 <- cnetplot(ego, categorySize = "pvalue", 
                          showCategory = 8, 
                          colorEdge = TRUE,
                          layout = "kk") +
                ggtitle(paste(title, "- Network Plot"))
            print(p3)
        }
        
        # Enrichment map if enough terms
        if (nrow(ego) >= 5) {
            p4 <- emapplot(pairwise_termsim(ego), showCategory = 15) +
                ggtitle(paste(title, "- Enrichment Map"))
            print(p4)
        }
    } else {
        grid::grid.newpage()
        grid::grid.text(paste("No significant terms found for", title), 
                 gp = grid::gpar(fontsize = 16, col = "red"), 
                 x = 0.5, y = 0.5)
    }
}

# Create the PDF content
create_title_page()

# Summary page
grid::grid.newpage()
grid::grid.text("Analysis Summary", gp = grid::gpar(fontsize = 18, fontface = "bold"), x = 0.5, y = 0.9)
create_summary_table()

# Biological Process results
if (nrow(ego_bp) > 0) {
    plot_go_results(ego_bp, "Biological Process")
}

# Molecular Function results
if (nrow(ego_mf) > 0) {
    plot_go_results(ego_mf, "Molecular Function")
}

# Cellular Component results
if (nrow(ego_cc) > 0) {
    plot_go_results(ego_cc, "Cellular Component")
}

# Gene list page
grid::grid.newpage()
grid::grid.text("Input Gene List", gp = grid::gpar(fontsize = 18, fontface = "bold"), x = 0.5, y = 0.95)

# Display gene list in a table format (better for PDF)
gene_df <- data.frame(Gene_Symbol = gene_list)
gridExtra::grid.table(gene_df, rows = NULL, theme = gridExtra::ttheme_minimal(base_size = 8))

# Close PDF device
dev.off()

# Save individual CSV files for each ontology
if (nrow(ego_bp) > 0) {
    write.csv(ego_bp@result, "GO_BP_enrichment_results.csv", row.names = FALSE)
    print("Biological Process results saved to GO_BP_enrichment_results.csv")
}
if (nrow(ego_mf) > 0) {
    write.csv(ego_mf@result, "GO_MF_enrichment_results.csv", row.names = FALSE)
    print("Molecular Function results saved to GO_MF_enrichment_results.csv")
}
if (nrow(ego_cc) > 0) {
    write.csv(ego_cc@result, "GO_CC_enrichment_results.csv", row.names = FALSE)
    print("Cellular Component results saved to GO_CC_enrichment_results.csv")
}

# Save gene mapping
write.csv(gene_ids, "gene_symbol_to_entrez_mapping.csv", row.names = FALSE)
print("Gene mapping saved to gene_symbol_to_entrez_mapping.csv")

print("Analysis complete!")
print(paste("PDF report saved as: GO_Enrichment_Analysis_Results.pdf"))
print(paste("Biological Process terms:", nrow(ego_bp)))
print(paste("Molecular Function terms:", nrow(ego_mf)))
print(paste("Cellular Component terms:", nrow(ego_cc)))