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
  make_option(c("--dge"), type="character", 
              help="Path to the differential expression results (e.g., DE_all_results.csv)"),
  make_option(c("--outdir"), type="character", default="results/plots", 
              help="Output directory path")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ---------------------------------------------------------
# 3. READ DE RESULTS & PREPARE DATA
# ---------------------------------------------------------
de_results <- read.csv(opt$dge)

# Add Regulation Categories & Transformation[cite: 10]
de_results <- de_results %>%
  mutate(
    regulation = case_when(
      FDR < 0.05 & logFC >= 1  ~ 'Up-regulated',
      FDR < 0.05 & logFC <= -1 ~ 'Down-regulated',
      TRUE                     ~ 'Not_significant'
    ),
    neg_log10_FDR = -log10(FDR + 1e-300)
  )

# Top 5 Up / Down Genes for Volcano Labels[cite: 10]
top_up <- de_results %>% filter(regulation == "Up-regulated") %>% arrange(FDR) %>% head(5)
top_down <- de_results %>% filter(regulation == "Down-regulated") %>% arrange(FDR) %>% head(5)
top_genes <- bind_rows(top_up, top_down)

# Color Scheme[cite: 10]
color_palette <- c(
  'Up-regulated'    = '#D55E00',
  'Down-regulated'  = '#0072B2',
  'Not_significant' = 'grey70'
)

# ---------------------------------------------------------
# 4. GENERATE PLOTS
# ---------------------------------------------------------
# VOLCANO PLOT[cite: 10]
p_volcano <- ggplot(de_results, aes(x = logFC, y = neg_log10_FDR, color = regulation)) +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_vline(xintercept = c(-1, 1), linetype = 'dashed', color = 'black') +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = 'black') +
  geom_text_repel(
    data = top_genes, aes(label = GeneName),
    color = "black", size = 3.5, fontface = "bold",
    box.padding = 0.5, max.overlaps = Inf
  ) +
  scale_color_manual(values = color_palette) +
  theme_classic(base_size = 13) +
  labs(title = "Volcano Plot", x = "log2 Fold Change", y = "-log10(FDR)", color = "Regulation")

# MA PLOT[cite: 10]
p_ma <- ggplot(de_results, aes(x = logCPM, y = logFC, color = regulation)) +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_hline(yintercept = c(-1, 0, 1), linetype = c('dashed', 'solid', 'dashed'), color = 'black') +
  scale_color_manual(values = color_palette) +
  theme_classic(base_size = 13) +
  labs(title = "MA Plot", x = "Average Expression (logCPM)", y = "log2 Fold Change", color = "Regulation")

# ---------------------------------------------------------
# 5. RENDER AND SAVE PLOTS
# ---------------------------------------------------------
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# Save Volcano Plot[cite: 10]
volcano_pdf <- file.path(opt$outdir, "volcano_plot.pdf")
volcano_png <- file.path(opt$outdir, "volcano_plot.png")
ggsave(volcano_pdf, p_volcano, width = 7.5, height = 5.5)
ggsave(volcano_png, p_volcano, width = 7.5, height = 5.5, dpi = 300)

# Save MA Plot[cite: 10]
ma_pdf <- file.path(opt$outdir, "MA_plot.pdf")
ma_png <- file.path(opt$outdir, "MA_plot.png")
ggsave(ma_pdf, p_ma, width = 7.5, height = 5.5)
ggsave(ma_png, p_ma, width = 7.5, height = 5.5, dpi = 300)

cat("\n======================================================\n")
cat("              VOLCANO & MA PLOTS COMPLETED            \n")
cat("======================================================\n")
cat("Saved Volcano PDF :", volcano_pdf, "\n")
cat("Saved Volcano PNG :", volcano_png, "\n")
cat("Saved MA PDF      :", ma_pdf, "\n")
cat("Saved MA PNG      :", ma_png, "\n")
cat("======================================================\n")