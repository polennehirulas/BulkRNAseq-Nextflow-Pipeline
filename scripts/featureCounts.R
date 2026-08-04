# 1. Load Required Libraries
if (!requireNamespace("Rsubread", quietly = TRUE)) {
  BiocManager::install("Rsubread")
}
library(Rsubread)
library(optparse)

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--bam_dir"), type="character", default="results/bam", 
              help="Directory containing BAM files"),
  make_option(c("--gtf"), type="character", default="references/Homo_sapiens.GRCh38.110.gtf", 
              help="Path to the GTF reference file"),
  make_option(c("--outdir"), type="character", default="results", 
              help="Output directory path for count matrix and lengths"),
  make_option(c("--threads"), type="integer", default=6, 
              help="Number of CPU threads to use")
)

# Parse the arguments provided by Nextflow/Terminal
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. LOCATE BAM FILES
# ---------------------------------------------------------
bam_files <- list.files(opt$bam_dir, pattern = "\\.bam$", full.names = TRUE)
cat("Found BAM files:\n")
print(bam_files)

# Stop if no BAM files are found
if (length(bam_files) == 0) {
  stop("Error: No .bam files found in the specified directory.")
}

# ---------------------------------------------------------
# 4. RUN FEATURECOUNTS
# ---------------------------------------------------------
cat("\nRunning featureCounts...\n")
fc <- featureCounts(
  files = bam_files,
  annot.ext = opt$gtf,
  isGTFAnnotationFile = TRUE,
  isPairedEnd = TRUE,
  GTF.featureType = "exon",
  GTF.attrType = "gene_id",
  nthreads = opt$threads
)

# ---------------------------------------------------------
# 5. CLEAN COLUMN NAMES & EXTRACT GENE LENGTHS
# ---------------------------------------------------------
counts_mat <- fc$counts

# Strip directory path and .bam extension dynamically
colnames(counts_mat) <- gsub("\\.bam$", "", basename(colnames(counts_mat)))

# Extract gene lengths from the featureCounts object
gene_lengths <- data.frame(
  gene_id = fc$annotation$GeneID,
  length = fc$annotation$Length
)

# ---------------------------------------------------------
# 6. SAVE OUTPUTS
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

out_lengths <- file.path(opt$outdir, "gene_lengths.csv")
out_counts  <- file.path(opt$outdir, "count_matrix.csv")

write.csv(gene_lengths, out_lengths, row.names = FALSE, quote = FALSE)
write.csv(counts_mat, out_counts, quote = FALSE)

# ---------------------------------------------------------
# 7. PRINT COUNT MATRIX SUMMARY STATISTICS
# ---------------------------------------------------------
total_genes <- nrow(counts_mat)
gene_sums <- rowSums(counts_mat)
expressed_genes <- sum(gene_sums > 0)
filtered_genes <- sum(gene_sums >= 10)
sample_totals <- colSums(counts_mat)

cat("\n======================================================\n")
cat("            COUNT MATRIX SUMMARY STATISTICS           \n")
cat("======================================================\n")
cat("Total Ensembl Features Tracked :", total_genes, "\n")
cat("Expressed Genes (rowSum > 0)   :", expressed_genes, "\n")
cat("Filtered Genes (rowSum >= 10)  :", filtered_genes, "\n\n")
cat("Total Mapped Reads per Sample:\n")
print(sample_totals)
cat("======================================================\n")
cat("Gene lengths saved to          :", out_lengths, "\n")
cat("Count matrix saved to          :", out_counts, "\n")
cat("======================================================\n")