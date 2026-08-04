# 1. Load Required Libraries
library(optparse)
library(edgeR)
library(dplyr)

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--counts"), type="character", 
              help="Path to the annotated count matrix (e.g., count_annotated.csv)"),
  make_option(c("--metadata"), type="character", 
              help="Path to the metadata file (e.g., metadata.csv)"),
  make_option(c("--outdir"), type="character", default="results", 
              help="Output directory path to save DGE results")
)

# Parse the arguments provided by Nextflow/Terminal
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. READ INPUT FILES 
# ---------------------------------------------------------
count_annotated <- read.csv(opt$counts)
metadata <- read.csv(opt$metadata)

# Extract sample column names[cite: 4]
sample_cols <- metadata$sample_id

# Prepare raw count matrix for edgeR[cite: 4]
count_matrix <- as.matrix(count_annotated[, sample_cols])
rownames(count_matrix) <- count_annotated$Geneid_clean

# Extract gene annotation metadata to pass to edgeR[cite: 4]
gene_annotations <- count_annotated %>%
  dplyr::select(Geneid_clean, GeneName, GeneType, chr, start, end, strand)

# ---------------------------------------------------------
# 4. CREATE edgeR DGEList OBJECT
# ---------------------------------------------------------
group <- factor(metadata$condition)
dge <- DGEList(counts = count_matrix, group = group, genes = gene_annotations)

# ---------------------------------------------------------
# 5. PERFORM TMM NORMALIZATION & ESTIMATE DISPERSIONS
# ---------------------------------------------------------
dge <- normLibSizes(dge)

cat("Estimating dispersions...\n")
dge <- estimateCommonDisp(dge, verbose = TRUE)
dge <- estimateTagwiseDisp(dge)

# ---------------------------------------------------------
# 6. RUN STATISTICAL TEST (exactTest)
# ---------------------------------------------------------
# Pair order: c("control", "treated") depending on your metadata[cite: 4]
group_levels <- levels(group)
cat("Testing comparison:", group_levels[1], "vs", group_levels[2], "\n")

test <- exactTest(dge, pair = group_levels[1:2])

# Extract all top tags[cite: 4]
de_results <- as.data.frame(topTags(test, n = Inf))

# ---------------------------------------------------------
# 7. ADD SIGNIFICANCE CATEGORIZATION
# ---------------------------------------------------------
# Note: Up = higher in condition 2, Down = lower in condition 2[cite: 4]
de_results <- de_results %>%
  mutate(
    significance = case_when(
      FDR < 0.05 & logFC >= 1  ~ paste0("Up_in_", group_levels[2]),
      FDR < 0.05 & logFC <= -1 ~ paste0("Down_in_", group_levels[2]),
      FDR < 0.05               ~ "FDR_significant",
      TRUE                     ~ "Not_significant"
    )
  )

# ---------------------------------------------------------
# 8. EXPORT RESULTS TABLE
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(opt$outdir, "DE_all_results.csv")
write.csv(de_results, out_file, row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------
# 9. PRINT CONSOLE SUMMARY
# ---------------------------------------------------------
n_total <- nrow(de_results)
n_up <- sum(de_results$FDR < 0.05 & de_results$logFC >= 1, na.rm = TRUE)
n_down <- sum(de_results$FDR < 0.05 & de_results$logFC <= -1, na.rm = TRUE)
n_fdr_only <- sum(de_results$FDR < 0.05 & abs(de_results$logFC) < 1, na.rm = TRUE)

cat("\n======================================================\n")
cat("       edgeR DIFFERENTIAL EXPRESSION SUMMARY          \n")
cat("======================================================\n")
cat("Total Genes Evaluated         :", n_total, "\n")
cat("Significantly Up-regulated    :", n_up, "\n")
cat("Significantly Down-regulated  :", n_down, "\n")
cat("FDR < 0.05 (FC < 2 fold)      :", n_fdr_only, "\n")
cat("Not Significant               :", n_total - (n_up + n_down + n_fdr_only), "\n\n")
cat("Saved Table Path              :", out_file, "\n")
cat("======================================================\n")