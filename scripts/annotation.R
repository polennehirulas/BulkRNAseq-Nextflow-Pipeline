# 1. Load Required Libraries
library(optparse)
library(GenomicRanges)
library(dplyr)
library(rtracklayer)

# ---------------------------------------------------------
# 2. SET UP COMMAND-LINE ARGUMENTS
# ---------------------------------------------------------
option_list <- list(
  make_option(c("--counts"), type="character", 
              help="Path to the filtered count matrix (e.g., counts_filtered.csv)"),
  make_option(c("--gtf"), type="character", 
              help="Path to the GTF reference file"),
  make_option(c("--outdir"), type="character", default="results", 
              help="Output directory path")
)

# Parse the arguments provided by Nextflow/Terminal
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. READ FILTERED COUNT MATRIX
# ---------------------------------------------------------
cat("Reading filtered count matrix...\n")
count_filtered <- read.csv(opt$counts, row.names = 1)

# Convert row names to a dataframe column with version removed for clean joining[cite: 3]
count_filtered <- count_filtered %>%
  mutate(Geneid_clean = gsub("\\..*", "", rownames(count_filtered)))

# ---------------------------------------------------------
# 4. IMPORT GTF ANNOTATION FILE
# ---------------------------------------------------------
cat("Importing GTF annotation file...\n")
gtf <- rtracklayer::import(opt$gtf)

# Extract gene-level records only[cite: 3]
gtf_gene <- gtf[gtf$type == "gene"]

# ---------------------------------------------------------
# 5. CREATE ANNOTATION DATA FRAME
# ---------------------------------------------------------
# Handle column variability in GTF files safely[cite: 3]
annotation <- data.frame(
  Geneid   = mcols(gtf_gene)$gene_id,
  GeneName = if ("gene_name" %in% colnames(mcols(gtf_gene))) mcols(gtf_gene)$gene_name else mcols(gtf_gene)$gene_id,
  GeneType = if ("gene_biotype" %in% colnames(mcols(gtf_gene))) mcols(gtf_gene)$gene_biotype else mcols(gtf_gene)$gene_type,
  chr      = as.character(seqnames(gtf_gene)),
  start    = start(gtf_gene),
  end      = end(gtf_gene),
  strand   = as.character(strand(gtf_gene))
)

# Strip version suffix (e.g. ENSG00000000003.15 -> ENSG00000000003)[cite: 3]
annotation <- annotation %>%
  mutate(Geneid_clean = gsub("\\..*", "", Geneid)) %>%
  distinct(Geneid_clean, .keep_all = TRUE)

# ---------------------------------------------------------
# 6. JOIN FILTERED COUNTS WITH ANNOTATION DATA
# ---------------------------------------------------------
count_annotated <- count_filtered %>%
  left_join(annotation, by = "Geneid_clean")

# ---------------------------------------------------------
# 7. SAVE ANNOTATED TABLE
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(opt$outdir, "count_annotated.csv")
write.csv(count_annotated, out_file, quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------
# 8. PRINT CONSOLE SUMMARY
# ---------------------------------------------------------
cat("\n======================================================\n")
cat("          GENE ANNOTATION SUMMARY STATISTICS          \n")
cat("======================================================\n")
cat("Filtered Genes Input           :", nrow(count_filtered), "\n")
cat("Successfully Annotated Genes   :", sum(!is.na(count_annotated$GeneName)), "\n")
cat("Saved Output Path              :", out_file, "\n")
cat("======================================================\n")