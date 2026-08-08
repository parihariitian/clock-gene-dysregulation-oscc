# ══════════════════════════════════════════════════════════════
# COMPLETE DESeq2 ANALYSIS — TONGUE SITE
# ══════════════════════════════════════════════════════════════
setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")
library(DESeq2)
library(tidyverse)
library(ggplot2)
library(ggrepel)

# ── STEP 1: Load Tongue site data ──────────────────────────────
message("=== STEP 1: Loading data ===")

tongue_counts_raw <- read.csv(
  "OSCC_Custom_Filtered_Matrices/Tongue_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)

tongue_meta_deseq <- read.csv(
  "OSCC_Custom_Filtered_Matrices/Tongue_Metadata.csv",
  check.names = FALSE
)

message(paste("Count matrix:", nrow(tongue_counts_raw),
              "genes x", ncol(tongue_counts_raw), "samples"))
message(paste("Metadata rows:", nrow(tongue_meta_deseq)))

print(table(tongue_meta_deseq$Condition))

# ── Ensure column order matches metadata row order ──────────────
tongue_counts_raw <- tongue_counts_raw[, tongue_meta_deseq$barcode]

message(paste("\nValidation (columns match metadata):",
              all(colnames(tongue_counts_raw) ==
                    tongue_meta_deseq$barcode)))

# ── Convert counts to integer matrix ───────────────────────────
tongue_counts_matrix <- as.matrix(tongue_counts_raw)
mode(tongue_counts_matrix) <- "integer"

# Set rownames for metadata (must match count matrix colnames)
rownames(tongue_meta_deseq) <- tongue_meta_deseq$barcode

# ── STEP 2: Create DESeqDataSet object ──────────────────────────
message("\n=== STEP 2: Creating DESeqDataSet ===")

dds_tongue <- DESeqDataSetFromMatrix(
  countData = tongue_counts_matrix,
  colData   = tongue_meta_deseq,
  design    = ~Condition
)

message(paste("DESeq2 object created:",
              nrow(dds_tongue), "genes x",
              ncol(dds_tongue), "samples"))

# ── STEP 3: Set reference level ─────────────────────────────────
message("\n=== STEP 3: Setting reference level ===")

dds_tongue$Condition <- relevel(dds_tongue$Condition, ref = "Normal")
message(paste("Reference level set to: Normal"))
message(paste("Levels:", paste(levels(dds_tongue$Condition),
                               collapse = ", ")))

# ── STEP 4: Pre-filtering low count genes ────────────────────────
message("\n=== STEP 4: Pre-filtering ===")

message(paste("Before filtering:", nrow(dds_tongue), "genes"))

keep <- rowSums(counts(dds_tongue)) >= 10
dds_tongue <- dds_tongue[keep, ]

message(paste("After filtering :", nrow(dds_tongue), "genes"))

# ── STEP 5: Run DESeq2 ────────────────────────────────────────────
message("\n=== STEP 5: Running DESeq2 (this may take a while) ===")

dds_tongue <- DESeq(dds_tongue)

message("DESeq2 analysis complete!")

# Check size factors (normalization)
message("\nSize factors (first 10 samples):")
print(head(sizeFactors(dds_tongue), 10))

# Check dispersion estimates
message("\nDispersion summary:")
print(summary(dispersions(dds_tongue)))

# ── STEP 6: Extract results ───────────────────────────────────────
message("\n=== STEP 6: Extracting results (Tumor vs Normal) ===")

res_tongue <- results(dds_tongue,
                      contrast = c("Condition", "Tumor", "Normal"))

message("\nResults summary:")
summary(res_tongue)

message("\nFirst 10 rows of results:")
print(head(as.data.frame(res_tongue), 10))

# ── STEP 7: Shrink log fold changes ──────────────────────────────
message("\n=== STEP 7: Shrinking log fold changes ===")

if (!requireNamespace("ashr", quietly = TRUE)) {
  install.packages("ashr")
}
library(ashr)

res_tongue_shrunk <- lfcShrink(
  dds_tongue,
  contrast = c("Condition", "Tumor", "Normal"),
  type     = "ashr"
)

message("Shrinkage complete!")
message("\nFirst 10 rows after shrinkage:")
print(head(as.data.frame(res_tongue_shrunk), 10))

# ── STEP 8: Convert to dataframe and filter significant genes ───
message("\n=== STEP 8: Filtering significant genes ===")

res_tongue_df <- as.data.frame(res_tongue_shrunk)
res_tongue_df$Gene <- rownames(res_tongue_df)

# Remove rows with NA padj
res_tongue_df <- res_tongue_df %>%
  dplyr::filter(!is.na(padj))

message(paste("Total genes tested:", nrow(res_tongue_df)))

# Filter significant genes
sig_genes_tongue <- res_tongue_df %>%
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1)

message(paste("Significant genes (padj<0.05, |log2FC|>1):",
              nrow(sig_genes_tongue)))

# ── STEP 9: Classify Up/Down regulated ───────────────────────────
message("\n=== STEP 9: Classifying direction ===")

sig_genes_tongue <- sig_genes_tongue %>%
  dplyr::mutate(
    Direction = ifelse(log2FoldChange > 0,
                       "Upregulated", "Downregulated")
  )

message("\nDirection breakdown:")
print(table(sig_genes_tongue$Direction))

# Add direction column to full results too (for volcano plot)
res_tongue_df <- res_tongue_df %>%
  dplyr::mutate(
    Significance = dplyr::case_when(
      padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# ── STEP 10: Quality check plots ──────────────────────────────────
message("\n=== STEP 10: Generating QC plots ===")

# Plot 1 — MA Plot
png("DESeq2_MAplot_Tongue.png",
    width = 8, height = 7, units = "in", res = 300, bg = "white")
plotMA(res_tongue_shrunk,
       main = "MA Plot — Tongue (Tumor vs Normal)",
       ylim = c(-8, 8))
dev.off()
message("Saved: DESeq2_MAplot_Tongue.png")

# Plot 2 — Volcano Plot
volcano_colors <- c("Upregulated"     = "#F44336",
                    "Downregulated"  = "#2196F3",
                    "Not Significant"= "gray70")

top_genes_label <- res_tongue_df %>%
  dplyr::filter(Significance != "Not Significant") %>%
  dplyr::arrange(padj) %>%
  head(15)

p_volcano <- ggplot(res_tongue_df,
                    aes(x = log2FoldChange,
                        y = -log10(padj),
                        color = Significance)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_vline(xintercept = c(-1, 1),
             linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed", color = "black") +
  scale_color_manual(values = volcano_colors) +
  ggrepel::geom_text_repel(
    data = top_genes_label,
    aes(label = Gene),
    size = 3, max.overlaps = 15
  ) +
  labs(
    title    = "Volcano Plot — Tongue (Tumor vs Normal)",
    subtitle = paste0("Significant genes: ",
                      nrow(sig_genes_tongue),
                      " (padj<0.05, |log2FC|>1)"),
    x        = "log2 Fold Change",
    y        = "-log10(adjusted p-value)",
    color    = "Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size = 14, face = "bold",
                                 hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5,
                                 color = "gray40")
  )

ggsave("DESeq2_VolcanoPlot_Tongue.png", plot = p_volcano,
       width = 10, height = 8, dpi = 300, bg = "white")
message("Saved: DESeq2_VolcanoPlot_Tongue.png")

# ── STEP 11: Save all results ──────────────────────────────────────
message("\n=== STEP 11: Saving results ===")

output_dir_deseq <- "DESeq2_Results_Tongue"
if (!dir.exists(output_dir_deseq)) dir.create(output_dir_deseq)

write.csv(res_tongue_df,
          file.path(output_dir_deseq, "Tongue_All_Genes_Results.csv"),
          row.names = FALSE)

write.csv(sig_genes_tongue,
          file.path(output_dir_deseq, "Tongue_Significant_DEGs.csv"),
          row.names = FALSE)

up_genes <- sig_genes_tongue %>% dplyr::filter(Direction == "Upregulated")
down_genes <- sig_genes_tongue %>% dplyr::filter(Direction == "Downregulated")

write.csv(up_genes,
          file.path(output_dir_deseq, "Tongue_Upregulated_Genes.csv"),
          row.names = FALSE)

write.csv(down_genes,
          file.path(output_dir_deseq, "Tongue_Downregulated_Genes.csv"),
          row.names = FALSE)

# Save normalized counts too
norm_counts_tongue <- counts(dds_tongue, normalized = TRUE)
write.csv(norm_counts_tongue,
          file.path(output_dir_deseq, "Tongue_Normalized_Counts.csv"),
          row.names = TRUE)

message("\n=== ALL FILES SAVED ===")
message(paste("Folder:", output_dir_deseq))
message("  1. Tongue_All_Genes_Results.csv")
message("  2. Tongue_Significant_DEGs.csv")
message("  3. Tongue_Upregulated_Genes.csv")
message("  4. Tongue_Downregulated_Genes.csv")
message("  5. Tongue_Normalized_Counts.csv")
message("  6. DESeq2_MAplot_Tongue.png")
message("  7. DESeq2_VolcanoPlot_Tongue.png")

# ── FINAL SUMMARY ───────────────────────────────────────────────────
message("\n=== FINAL DESeq2 SUMMARY (Tongue) ===")
message(paste("Total genes tested      :", nrow(res_tongue_df)))
message(paste("Significant DEGs        :", nrow(sig_genes_tongue)))
message(paste("Upregulated in Tumor    :", nrow(up_genes)))
message(paste("Downregulated in Tumor  :", nrow(down_genes)))




# ══════════════════════════════════════════════════════════════
# STEP 1: ENSEMBL ID → GENE SYMBOL MAPPING (using TCGA gene_info)
# ══════════════════════════════════════════════════════════════

message("Creating Ensembl ID to Gene Symbol mapping...")

# ── Use gene_info_tcga (already loaded, has gene_id + gene_name) ──
gene_id_symbol_map <- as.data.frame(gene_info_tcga) %>%
  dplyr::mutate(
    Ensembl_ID = gsub("\\..*", "", rownames(.))
  ) %>%
  dplyr::select(Ensembl_ID, gene_name) %>%
  dplyr::distinct(Ensembl_ID, .keep_all = TRUE)

colnames(gene_id_symbol_map) <- c("Gene", "Gene_Symbol")

message(paste("Total gene mappings available:", nrow(gene_id_symbol_map)))
print(head(gene_id_symbol_map, 10))

# ── Verify circadian genes are present in mapping ──────────────
circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1", "CRY2", "NR1D1", "NR1D2",
                     "GAPDH", "RORA", "RORB", "RORC")

message("\nChecking circadian genes in mapping:")
circadian_check <- gene_id_symbol_map %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)
print(circadian_check)

# Note: BMAL1 is also known as ARNTL — check alternate name
if (!"BMAL1" %in% circadian_check$Gene_Symbol) {
  message("\nBMAL1 not found directly — checking ARNTL (alternate name)...")
  bmal1_check <- gene_id_symbol_map %>%
    dplyr::filter(Gene_Symbol == "ARNTL")
  print(bmal1_check)
}

message(paste("\nFound", nrow(circadian_check), "out of",
              length(circadian_genes), "circadian genes"))



# ══════════════════════════════════════════════════════════════
# STEP 2: ANNOTATE RESULTS WITH GENE SYMBOLS
# ══════════════════════════════════════════════════════════════

message("Annotating DESeq2 results with gene symbols...")

# Add BMAL1/ARNTL to mapping with a friendly label
gene_id_symbol_map <- gene_id_symbol_map %>%
  dplyr::mutate(
    Gene_Symbol = ifelse(Gene_Symbol == "ARNTL",
                         "BMAL1", Gene_Symbol)
  )

# ── Merge gene symbols into results dataframe ──────────────────
res_tongue_df <- res_tongue_df %>%
  dplyr::left_join(gene_id_symbol_map, by = "Gene")

# Check how many genes got a symbol
message(paste("Genes with symbol mapped:",
              sum(!is.na(res_tongue_df$Gene_Symbol))))
message(paste("Genes without symbol    :",
              sum(is.na(res_tongue_df$Gene_Symbol))))

# For genes without symbol, use Ensembl ID as fallback label
res_tongue_df <- res_tongue_df %>%
  dplyr::mutate(
    Gene_Symbol = ifelse(is.na(Gene_Symbol), Gene, Gene_Symbol)
  )

message("\nFirst 10 rows with gene symbols:")
print(head(res_tongue_df[, c("Gene", "Gene_Symbol",
                             "log2FoldChange", "padj")], 10))

# ── Define circadian genes of interest ──────────────────────────
circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1", "CRY2", "NR1D1", "NR1D2",
                     "GAPDH", "RORA", "RORB", "RORC")

# Extract circadian gene results
circadian_results <- res_tongue_df %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

message("\n=== CIRCADIAN GENES — DESeq2 RESULTS (Tongue) ===")
print(circadian_results[, c("Gene", "Gene_Symbol",
                            "log2FoldChange", "pvalue", "padj",
                            "Significance")])

# Save circadian genes summary
write.csv(
  circadian_results,
  "DESeq2_Results_Tongue/Circadian_Genes_Results_Tongue.csv",
  row.names = FALSE
)
message("\nSaved: Circadian_Genes_Results_Tongue.csv")

# Also save sig_genes_tongue with symbols
sig_genes_tongue <- sig_genes_tongue %>%
  dplyr::left_join(gene_id_symbol_map, by = "Gene") %>%
  dplyr::mutate(Gene_Symbol = ifelse(is.na(Gene_Symbol),
                                     Gene, Gene_Symbol))

write.csv(
  sig_genes_tongue,
  "DESeq2_Results_Tongue/Tongue_Significant_DEGs_WithSymbols.csv",
  row.names = FALSE
)
write.csv(
  res_tongue_df,
  "DESeq2_Results_Tongue/Tongue_All_Genes_WithSymbols.csv",
  row.names = FALSE
)
message("Saved: Tongue_Significant_DEGs_WithSymbols.csv")
message("Saved: Tongue_All_Genes_WithSymbols.csv")







# ══════════════════════════════════════════════════════════════
# STEP 3: VOLCANO PLOT — Gene Symbols + Circadian Gene Labels
# ══════════════════════════════════════════════════════════════

library(ggplot2)
library(ggrepel)

volcano_colors <- c("Upregulated"     = "#F44336",
                    "Downregulated"  = "#2196F3",
                    "Not Significant"= "gray70")

# Top 15 most significant genes (for general labeling)
top_genes_label <- res_tongue_df %>%
  dplyr::filter(Significance != "Not Significant") %>%
  dplyr::arrange(padj) %>%
  head(15)

# Circadian genes — ALWAYS labeled regardless of significance
circadian_label_df <- res_tongue_df %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

p_volcano2 <- ggplot(res_tongue_df,
                     aes(x = log2FoldChange,
                         y = -log10(padj),
                         color = Significance)) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_vline(xintercept = c(-1, 1),
             linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed", color = "black") +
  scale_color_manual(values = volcano_colors) +
  # Top significant genes — small gray labels
  ggrepel::geom_text_repel(
    data = top_genes_label,
    aes(label = Gene_Symbol),
    size = 3, color = "gray30",
    max.overlaps = 20,
    segment.color = "gray50"
  ) +
  # Circadian genes — highlighted with bigger black points + bold labels
  geom_point(data = circadian_label_df,
             aes(x = log2FoldChange, y = -log10(padj)),
             color = "black", size = 3, shape = 21,
             fill = "yellow", stroke = 1) +
  ggrepel::geom_text_repel(
    data = circadian_label_df,
    aes(label = Gene_Symbol),
    size = 4, fontface = "bold", color = "black",
    box.padding = 0.5, max.overlaps = 20,
    segment.color = "black", min.segment.length = 0
  ) +
  labs(
    title    = "Volcano Plot — Tongue (Tumor vs Normal)",
    subtitle = paste0("Significant genes: ", nrow(sig_genes_tongue),
                      " | Circadian genes highlighted (yellow)"),
    x        = "log2 Fold Change",
    y        = "-log10(adjusted p-value)",
    color    = "Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size = 14, face = "bold",
                                 hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5,
                                 color = "gray40")
  )

ggsave("DESeq2_VolcanoPlot_Tongue_WithSymbols.png",
       plot = p_volcano2, width = 12, height = 9,
       dpi = 300, bg = "white")
message("Saved: DESeq2_VolcanoPlot_Tongue_WithSymbols.png")



# ══════════════════════════════════════════════════════════════
# STEP 4: MA PLOT — Gene Symbols + Circadian Gene Labels
# ══════════════════════════════════════════════════════════════

# Build MA plot data manually (so we can add custom labels)
ma_df <- res_tongue_df %>%
  dplyr::filter(!is.na(baseMean) & baseMean > 0) %>%
  dplyr::mutate(
    Significant = ifelse(padj < 0.1, "Significant", "Not Significant")
  )

ma_circadian_df <- ma_df %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

p_ma2 <- ggplot(ma_df,
                aes(x = baseMean, y = log2FoldChange,
                    color = Significant)) +
  geom_point(alpha = 0.4, size = 1) +
  scale_x_log10() +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  scale_color_manual(values = c("Significant"     = "#2196F3",
                                "Not Significant" = "gray60")) +
  # Circadian genes highlighted
  geom_point(data = ma_circadian_df,
             aes(x = baseMean, y = log2FoldChange),
             color = "black", size = 3, shape = 21,
             fill = "yellow", stroke = 1) +
  ggrepel::geom_text_repel(
    data = ma_circadian_df,
    aes(label = Gene_Symbol),
    size = 4, fontface = "bold", color = "black",
    box.padding = 0.5, max.overlaps = 20,
    segment.color = "black", min.segment.length = 0
  ) +
  labs(
    title    = "MA Plot — Tongue (Tumor vs Normal)",
    subtitle = "Circadian genes highlighted (yellow)",
    x        = "Mean of Normalized Counts (log scale)",
    y        = "log2 Fold Change",
    color    = "Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size = 14, face = "bold",
                                 hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5,
                                 color = "gray40")
  )

ggsave("DESeq2_MAplot_Tongue_WithSymbols.png",
       plot = p_ma2, width = 11, height = 8,
       dpi = 300, bg = "white")
message("Saved: DESeq2_MAplot_Tongue_WithSymbols.png")

message("\n=== ALL DONE ===")
message("Files created:")
message("  1. Circadian_Genes_Results_Tongue.csv")
message("  2. Tongue_Significant_DEGs_WithSymbols.csv")
message("  3. Tongue_All_Genes_WithSymbols.csv")
message("  4. DESeq2_VolcanoPlot_Tongue_WithSymbols.png")
message("  5. DESeq2_MAplot_Tongue_WithSymbols.png")

library(readr)
write_csv(gene_id_symbol_map, "gene_id_symbol_map.csv")
wwwwwwwwwwwwwwww



