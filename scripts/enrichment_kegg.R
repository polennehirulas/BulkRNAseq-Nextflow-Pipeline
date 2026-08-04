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
  make_option(c("--outdir"), type="character", default="results", 
              help="Output directory path for KEGG results")
)

# Parse the arguments
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. READ DIFFERENTIAL EXPRESSION RESULTS
# ---------------------------------------------------------
de_results <- read.csv(opt$dge)

# Filter Significant DE Genes (FDR < 0.05 & |logFC| >= 1)[cite: 6]
sig_genes <- de_results %>%
  filter(FDR < 0.05, abs(logFC) >= 1)

# Extract unique gene symbols[cite: 6]
gene_symbols <- unique(sig_genes$GeneName)
gene_symbols <- gene_symbols[!is.na(gene_symbols) & gene_symbols != ""]

cat("Number of unique gene symbols submitted:", length(gene_symbols), "\n")

# ---------------------------------------------------------
# 4. MAP GENE SYMBOLS TO ENTREZ IDS
# ---------------------------------------------------------
gene_conversion <- bitr(
  gene_symbols,
  fromType = 'SYMBOL',
  toType   = 'ENTREZID',
  OrgDb    = org.Hs.eg.db
)

entrez_ids <- unique(gene_conversion$ENTREZID)
cat("Successfully mapped to", length(entrez_ids), "unique Entrez IDs.\n")

# ---------------------------------------------------------
# 5. RUN KEGG PATHWAY ENRICHMENT
# ---------------------------------------------------------
cat("Querying KEGG database for human pathways (hsa)...\n")
kegg_result <- enrichKEGG(
  gene         = entrez_ids,
  organism     = 'hsa',
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  pAdjustMethod = 'BH'
)

# Convert Entrez IDs to readable Gene Symbols in result table[cite: 6]
kegg_result <- setReadable(
  kegg_result,
  OrgDb   = org.Hs.eg.db,
  keyType = 'ENTREZID'
)

# ---------------------------------------------------------
# 6. EXPORT RESULTS TABLE
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
kegg_df <- as.data.frame(kegg_result)

out_csv <- file.path(opt$outdir, "KEGG_results.csv")
write.csv(kegg_df, out_csv, row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------
# 7. GENERATE & SAVE DOTPLOT
# ---------------------------------------------------------
p_dot_kegg <- dotplot(kegg_result, showCategory = 20) +
  ggtitle("KEGG Pathway Enrichment") +
  theme_bw(base_size = 12)

# Display Plot in RStudio[cite: 6]
print(p_dot_kegg)

# Save Outputs (PDF + PNG)[cite: 6]
out_pdf <- file.path(opt$outdir, "KEGG_dotplot.pdf")
out_png <- file.path(opt$outdir, "KEGG_dotplot.png")

ggsave(out_pdf, plot = p_dot_kegg, width = 8, height = 7)
ggsave(out_png, plot = p_dot_kegg, width = 8, height = 7, dpi = 300)

# ---------------------------------------------------------
# 8. PRINT CONSOLE SUMMARY
# ---------------------------------------------------------
cat("\n======================================================\n")
cat("          KEGG PATHWAY ANALYSIS COMPLETED             \n")
cat("======================================================\n")
cat("Total Enriched KEGG Pathways Found :", nrow(kegg_df), "\n")
cat("Saved Results Table                 :", out_csv, "\n")
cat("Saved PDF Plot                      :", out_pdf, "\n")
cat("Saved PNG Plot                      :", out_png, "\n")
cat("======================================================\n")