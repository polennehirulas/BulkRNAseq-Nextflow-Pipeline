# 1. Load Required Libraries
library(optparse)
library(pheatmap)
library(RColorBrewer)
library(dplyr)

while (dev.cur() > 1) dev.off()

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--tpm"), type="character", 
              help="Path to the filtered TPM matrix"),
  make_option(c("--metadata"), type="character", 
              help="Path to the metadata file"),
  make_option(c("--outdir"), type="character", default="results/plots", 
              help="Output directory path")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. READ FILTERED TPM AND METADATA TABLES
# ---------------------------------------------------------
tpm_filtered <- read.csv(opt$tpm, row.names = 1)
metadata <- read.csv(opt$metadata)

# Extract Sample Matrix & Perform log2(TPM + 1) Transformation[cite: 8]
sample_cols <- metadata$sample_id
tpm_matrix <- as.matrix(tpm_filtered[, sample_cols])
log_tpm <- log2(tpm_matrix + 1)

# Calculate Sample-to-Sample Spearman Correlation Matrix[cite: 8]
sample_cor <- cor(log_tpm, method = "spearman")

# ---------------------------------------------------------
# 4. RENDER AND SAVE HEATMAP
# ---------------------------------------------------------
annotation_col <- data.frame(
  condition = metadata$condition
)
rownames(annotation_col) <- metadata$sample_id

heatmap_colors <- colorRampPalette(
  rev(c("#08306b", "#2171b5", "#6baed6", "#deebf7"))
)(100)

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
plot_title <- "Sample-to-Sample Spearman Correlation\n"

# Define output paths[cite: 8]
out_pdf <- file.path(opt$outdir, "sample_correlation_heatmap.pdf")
out_png <- file.path(opt$outdir, "sample_correlation_heatmap.png")

# Save PDF (Using built-in filename argument)[cite: 8]
pheatmap(
  sample_cor, color = heatmap_colors, annotation_col = annotation_col,
  annotation_row = annotation_col, cluster_rows = TRUE, cluster_cols = TRUE,
  display_numbers = TRUE, number_format = "%.2f", main = plot_title,
  filename = out_pdf, width = 7, height = 6
)

# Save PNG (Using built-in filename argument)[cite: 8]
pheatmap(
  sample_cor, color = heatmap_colors, annotation_col = annotation_col,
  annotation_row = annotation_col, cluster_rows = TRUE, cluster_cols = TRUE,
  display_numbers = TRUE, number_format = "%.2f", main = plot_title,
  filename = out_png, width = 7, height = 6
)

# ---------------------------------------------------------
# 5. PRINT CORRELATION MATRIX & CONSOLE SUMMARY
# ---------------------------------------------------------
cat("\n======================================================\n")
cat("      SAMPLE SPEARMAN CORRELATION MATRIX              \n")
cat("======================================================\n")
print(round(sample_cor, 3))
cat("======================================================\n")
cat("Saved PDF Plot :", out_pdf, "\n")
cat("Saved PNG Plot :", out_png, "\n")
cat("======================================================\n")