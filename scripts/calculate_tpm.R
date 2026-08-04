# 1. Load Required Libraries
library(optparse)

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--counts"), type="character", 
              help="Path to the custom counts CSV file (from featureCounts)"),
  make_option(c("--lengths"), type="character", 
              help="Path to the gene lengths CSV file (from featureCounts)"),
  make_option(c("--outdir"), type="character", default="results", 
              help="Output directory path")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. CALCULATE TPM
# ---------------------------------------------------------
cat("\nLoading data for TPM calculation...\n")
counts <- read.csv(opt$counts, row.names = 1)
lengths_df <- read.csv(opt$lengths)

# Ensure the lengths match the exact order of the genes in the count matrix
lengths <- lengths_df$length[match(rownames(counts), lengths_df$gene_id)]

cat("Calculating Transcripts Per Kilobase Million (TPM)...\n")
# 1. Divide read counts by the length of each gene in kilobases (RPK)
rpk_matrix <- counts / (lengths / 1000)

# 2. Count up all the RPK values in a sample and divide by 1,000,000 (Scaling Factor)
scaling_factors <- colSums(rpk_matrix) / 1e6

# 3. Divide the RPK values by the scaling factor (TPM)
tpm_matrix <- sweep(rpk_matrix, 2, scaling_factors, "/")

# ---------------------------------------------------------
# 4. SAVE OUTPUT
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
out_tpm <- file.path(opt$outdir, "tpm_matrix.csv")

write.csv(tpm_matrix, out_tpm, quote = FALSE)

cat("\n======================================================\n")
cat("          TPM CALCULATION COMPLETED                   \n")
cat("======================================================\n")
cat("TPM matrix saved to:", out_tpm, "\n")
cat("======================================================\n")