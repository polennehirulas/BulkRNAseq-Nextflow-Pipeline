# 1. Load Required Libraries
library(optparse)
library(pheatmap)
library(dplyr)
library(RColorBrewer)

while (dev.cur() > 1) dev.off()

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--dge"), type="character", 
              help="Path to the differential expression results (e.g., DE_all_results.csv)"),
  make_option(c("--tpm"), type="character", 
              help="Path to the filtered TPM matrix"),
  make_option(c("--metadata"), type="character", 
              help="Path to the metadata file"),
  make_option(c("--outdir"), type="character", default="results/plots", 
              help="Output directory path")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. READ DE RESULTS, TPM MATRIX, AND METADATA
# ---------------------------------------------------------
de_results   <- read.csv(opt$dge)
tpm_filtered <- read.csv(opt$tpm, row.names = 1)
metadata     <- read.csv(opt$metadata)

# Ensure row names of TPM matrix use cleaned Ensembl IDs[cite: 7]
rownames(tpm_filtered) <- gsub("\\..*", "", rownames(tpm_filtered))

# Extract sample column matrix[cite: 7]
sample_cols <- metadata$sample_id
tpm_matrix  <- as.matrix(tpm_filtered[, sample_cols])

# ---------------------------------------------------------
# 4. FILTER SIGNIFICANT GENES & CALCULATE Z-SCORES
# ---------------------------------------------------------
sig_genes <- de_results %>%
  filter(FDR < 0.05, abs(logFC) >= 1)

cat("Number of significant DE genes selected for heatmap:", nrow(sig_genes), "\n")

# Subset TPM Matrix for Significant Genes[cite: 7]
tpm_sig <- tpm_matrix[rownames(tpm_matrix) %in% sig_genes$Geneid_clean, ]

# Calculate log2(TPM + 1) and Row Z-scores[cite: 7]
log_tpm_sig <- log2(tpm_sig + 1)

# Row-wise Z-score normalization: t(scale(t(x)))[cite: 7]
z_score <- t(scale(t(log_tpm_sig)))

# Remove any genes with zero variance (if any) to prevent NaN in scale[cite: 7]
z_score <- z_score[complete.cases(z_score), ]

# ---------------------------------------------------------
# 5. RENDER AND SAVE HEATMAP
# ---------------------------------------------------------
annotation_col <- data.frame(
  condition = metadata$condition
)
rownames(annotation_col) <- metadata$sample_id

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

heatmap_colors <- colorRampPalette(c("navy", "white", "firebrick3"))(100)
plot_title <- paste0("DE Genes Heatmap (Z-score, n=", nrow(z_score), ")\n")

# Define output paths[cite: 7]
out_pdf <- file.path(opt$outdir, "deg_expression_heatmap.pdf")
out_png <- file.path(opt$outdir, "deg_expression_heatmap.png")

# Save PDF (Using built-in filename argument)[cite: 7]
pheatmap(
  z_score, annotation_col = annotation_col, show_rownames = FALSE,
  cluster_rows = TRUE, cluster_cols = TRUE, color = heatmap_colors, 
  main = plot_title, filename = out_pdf, width = 7, height = 8
)

# Save PNG (Using built-in filename argument)[cite: 7]
pheatmap(
  z_score, annotation_col = annotation_col, show_rownames = FALSE,
  cluster_rows = TRUE, cluster_cols = TRUE, color = heatmap_colors, 
  main = plot_title, filename = out_png, width = 7, height = 8
)

cat("\n======================================================\n")
cat("          GENE EXPRESSION HEATMAP COMPLETED           \n")
cat("======================================================\n")
cat("Saved PDF Plot :", out_pdf, "\n")
cat("Saved PNG Plot :", out_png, "\n")
cat("======================================================\n")