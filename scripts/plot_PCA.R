# 1. Load Required Libraries
library(optparse)
library(ggplot2)
library(dplyr)
library(ggrepel)

while (dev.cur() > 1) dev.off()

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--tpm"), type="character", 
              help="Path to the filtered TPM matrix (e.g., tpm_filtered.csv)"),
  make_option(c("--metadata"), type="character", 
              help="Path to the metadata file (e.g., metadata.csv)"),
  make_option(c("--outdir"), type="character", default="results/plots", 
              help="Output directory path for plots")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. READ DATA AND PERFORM PCA
# ---------------------------------------------------------
tpm_filtered <- read.csv(opt$tpm, row.names = 1)
metadata <- read.csv(opt$metadata)

# Extract Sample Columns and Construct Matrix[cite: 9]
sample_cols <- metadata$sample_id
tpm_matrix <- as.matrix(tpm_filtered[, sample_cols])

# Log2 Transformation (+1 pseudocount to handle zeros)[cite: 9]
log_tpm <- log2(tpm_matrix + 1)

# Perform Principal Component Analysis (Samples as rows -> t())[cite: 9]
pca <- prcomp(t(log_tpm), center = TRUE, scale. = FALSE)

# Calculate Variance Percentage per PC[cite: 9]
pct <- (pca$sdev^2) / sum(pca$sdev^2) * 100
pc1_lbl <- paste0("PC1 (", round(pct[1], 2), "%)")
pc2_lbl <- paste0("PC2 (", round(pct[2], 2), "%)")

# Combine PCA Coordinates with Metadata[cite: 9]
pca_df <- as.data.frame(pca$x)
pca_df$sample_id <- rownames(pca_df)
pca_df <- left_join(pca_df, metadata, by = "sample_id")

# ---------------------------------------------------------
# 4. GENERATE AND SAVE PCA PLOT
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = sample_id), size = 3, show.legend = FALSE) + 
  theme_classic(base_size = 13) +
  labs(
    title = "PCA of RNA-seq Samples",
    x = pc1_lbl,
    y = pc2_lbl,
    color = "Condition"
  )

# Save Plot
out_pdf <- file.path(opt$outdir, "pca_plot.pdf")
out_png <- file.path(opt$outdir, "pca_plot.png")

ggsave(out_pdf, plot = pca_plot, width = 7, height = 5)
ggsave(out_png, plot = pca_plot, width = 7, height = 5, dpi = 300)

cat("\n======================================================\n")
cat("               PCA ANALYSIS COMPLETED                 \n")
cat("======================================================\n")
cat("PC1 Variance Explained : ", round(pct[1], 2), "%\n", sep = "")
cat("PC2 Variance Explained : ", round(pct[2], 2), "%\n", sep = "")
cat("Saved Output Plot      :", out_pdf, "\n")
cat("======================================================\n")