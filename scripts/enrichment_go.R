# 1. Load Required Libraries
library(optparse)
library(clusterProfiler)
library(org.Hs.eg.db) # Human annotation database
library(enrichplot)
library(ggplot2)
library(dplyr)

# Reset graphics device window
while (dev.cur() > 1) dev.off()

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--dge"), type="character", 
              help="Path to the differential expression results (e.g., DE_all_results.csv)"),
  make_option(c("--ont"), type="character", default="BP", 
              help="GO Ontology to test: BP, CC, or MF"),
  make_option(c("--outdir"), type="character", default="results", 
              help="Output directory path for GO results")
)

# Parse the arguments
opt <- parse_args(OptionParser(option_list=option_list))

# Map Ontology abbreviations to full names for titles
ont_names <- c("BP" = "Biological Process", 
               "CC" = "Cellular Component", 
               "MF" = "Molecular Function")
full_ont_name <- ont_names[opt$ont]

# ---------------------------------------------------------
# 3. READ DIFFERENTIAL EXPRESSION RESULTS
# ---------------------------------------------------------
de_results <- read.csv(opt$dge)

# Filter Significant Genes (FDR < 0.05 & |logFC| >= 1)
sig_genes <- de_results %>%
  filter(FDR < 0.05, abs(logFC) >= 1)

# Extract and clean unique Ensembl IDs
ensembl_ids <- gsub("\\..*", "", sig_genes$Geneid_clean)
ensembl_ids <- unique(ensembl_ids)

cat("Number of significant Ensembl IDs submitted to GO analysis:", length(ensembl_ids), "\n")

# ---------------------------------------------------------
# 4. RUN GO ENRICHMENT ANALYSIS
# ---------------------------------------------------------
cat("Running GO (", opt$ont, ") enrichment analysis...\n", sep="")
ego <- enrichGO(
  gene          = ensembl_ids,
  OrgDb         = org.Hs.eg.db,
  keyType       = 'ENSEMBL',
  ont           = opt$ont,
  pAdjustMethod = 'BH',
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE # Converts Ensembl IDs to readable HGNC Gene Symbols
)

# ---------------------------------------------------------
# 5. EXPORT OUTPUT TABLE
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
go_results <- as.data.frame(ego)

out_csv <- file.path(opt$outdir, paste0("GO_", opt$ont, "_results.csv"))
write.csv(go_results, out_csv, row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------
# 6. GENERATE & SAVE DOTPLOT
# ---------------------------------------------------------
p_dot <- dotplot(ego, showCategory = 20) +
  ggtitle(paste("GO", full_ont_name, "Enrichment")) +
  theme_bw(base_size = 12)

# Display Plot in RStudio
print(p_dot)

# Save Outputs (PDF + PNG)
out_pdf <- file.path(opt$outdir, paste0("GO_", opt$ont, "_dotplot.pdf"))
out_png <- file.path(opt$outdir, paste0("GO_", opt$ont, "_dotplot.png"))

ggsave(out_pdf, plot = p_dot, width = 8, height = 7)
ggsave(out_png, plot = p_dot, width = 8, height = 7, dpi = 300)

# ---------------------------------------------------------
# 7. PRINT CONSOLE SUMMARY
# ---------------------------------------------------------
cat("\n======================================================\n")
cat("          GO ENRICHMENT ANALYSIS COMPLETED            \n")
cat("======================================================\n")
cat("Total Enriched GO Terms Found :", nrow(go_results), "\n")
cat("Saved Results Table            :", out_csv, "\n")
cat("Saved PDF Plot                 :", out_pdf, "\n")
cat("Saved PNG Plot                 :", out_png, "\n")
cat("======================================================\n")
