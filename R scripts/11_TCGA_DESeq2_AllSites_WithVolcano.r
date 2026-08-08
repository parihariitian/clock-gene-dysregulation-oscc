# COMPLETE DESeq2 ANALYSIS — ALL_SITES
# ══════════════════════════════════════════════════════════════════
# COMPLETE DESeq2 ANALYSIS — TCGA-HNSC ALL_SITES (Custom Filtered)
# with Circadian Gene Labeling in Volcano Plot
# ══════════════════════════════════════════════════════════════════

library(DESeq2)
library(tidyverse)
library(ggplot2)
library(ggrepel)

setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")

# ════════════════════════════════════════════════════════════════
# STEP 1: LOAD ALL_SITES CUSTOM FILTERED DATA
# ════════════════════════════════════════════════════════════════
message("=== STEP 1: Loading ALL_SITES data ===")

allsites_counts_raw <- read.csv(
  "OSCC_Custom_Filtered_Matrices/ALL_SITES_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)

allsites_meta_deseq <- read.csv(
  "OSCC_Custom_Filtered_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)

message(paste("Count matrix:", nrow(allsites_counts_raw),
              "genes x", ncol(allsites_counts_raw), "samples"))
message(paste("Metadata rows:", nrow(allsites_meta_deseq)))

print(table(allsites_meta_deseq$Condition))
print(table(allsites_meta_deseq$Primary_Site_Group,
            allsites_meta_deseq$Condition))

# ── Ensure column order matches metadata row order ──────────────
allsites_counts_raw <- allsites_counts_raw[, allsites_meta_deseq$barcode]

message(paste("\nValidation (columns match metadata):",
              all(colnames(allsites_counts_raw) ==
                    allsites_meta_deseq$barcode)))

# ── Convert counts to integer matrix ───────────────────────────
allsites_counts_matrix <- as.matrix(allsites_counts_raw)
mode(allsites_counts_matrix) <- "integer"

rownames(allsites_meta_deseq) <- allsites_meta_deseq$barcode

# ════════════════════════════════════════════════════════════════
# STEP 2: CREATE DESeqDataSet OBJECT
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 2: Creating DESeqDataSet ===")

dds_allsites <- DESeqDataSetFromMatrix(
  countData = allsites_counts_matrix,
  colData   = allsites_meta_deseq,
  design    = ~Condition
)

message(paste("DESeq2 object created:",
              nrow(dds_allsites), "genes x",
              ncol(dds_allsites), "samples"))

# ── Set reference level ──────────────────────────────────────────
dds_allsites$Condition <- relevel(dds_allsites$Condition, ref = "Normal")
message(paste("Reference level set to: Normal"))
message(paste("Levels:", paste(levels(dds_allsites$Condition), collapse = ", ")))

# ── Pre-filtering low count genes ────────────────────────────────
message(paste("\nBefore pre-filter:", nrow(dds_allsites), "genes"))
keep <- rowSums(counts(dds_allsites)) >= 10
dds_allsites <- dds_allsites[keep, ]
message(paste("After pre-filter :", nrow(dds_allsites), "genes"))

# ════════════════════════════════════════════════════════════════
# STEP 3: RUN DESeq2
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 3: Running DESeq2 (this may take a while) ===")

dds_allsites <- DESeq(dds_allsites)
message("DESeq2 analysis complete!")

message("\nSize factors (first 10 samples):")
print(head(sizeFactors(dds_allsites), 10))

message("\nDispersion summary:")
print(summary(dispersions(dds_allsites)))

# ════════════════════════════════════════════════════════════════
# STEP 4: EXTRACT RESULTS
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 4: Extracting results (Tumor vs Normal) ===")

res_allsites <- results(dds_allsites,
                        contrast = c("Condition", "Tumor", "Normal"))

message("\nResults summary:")
summary(res_allsites)

# ── Shrink log fold changes ──────────────────────────────────────
message("\nShrinking log fold changes (ashr)...")

if (!requireNamespace("ashr", quietly = TRUE)) install.packages("ashr")
library(ashr)

res_allsites_shrunk <- lfcShrink(
  dds_allsites,
  contrast = c("Condition", "Tumor", "Normal"),
  type     = "ashr"
)
message("Shrinkage complete!")

# ════════════════════════════════════════════════════════════════
# STEP 5: ANNOTATE WITH GENE SYMBOLS
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 5: Annotating with gene symbols ===")

res_allsites_df <- as.data.frame(res_allsites_shrunk)
res_allsites_df$Gene <- rownames(res_allsites_df)
res_allsites_df <- res_allsites_df %>% dplyr::filter(!is.na(padj))

message(paste("Total genes tested:", nrow(res_allsites_df)))

# ── Build/reuse gene_id_symbol_map ───────────────────────────────
if (!exists("gene_id_symbol_map")) {
  message("gene_id_symbol_map not found — checking for saved CSV...")
  
  if (file.exists("Gene_ID_to_Symbol_Mapping.csv")) {
    gene_id_symbol_map <- read.csv("Gene_ID_to_Symbol_Mapping.csv")
    message("Loaded mapping from saved CSV.")
  } else if (exists("gene_info_tcga")) {
    message("Building mapping from gene_info_tcga...")
    gene_id_symbol_map <- as.data.frame(gene_info_tcga) %>%
      dplyr::mutate(Ensembl_ID = gsub("\\..*", "", rownames(.))) %>%
      dplyr::select(Ensembl_ID, gene_name) %>%
      dplyr::distinct(Ensembl_ID, .keep_all = TRUE)
    colnames(gene_id_symbol_map) <- c("Gene", "Gene_Symbol")
    gene_id_symbol_map <- gene_id_symbol_map %>%
      dplyr::mutate(Gene_Symbol = ifelse(Gene_Symbol == "ARNTL",
                                         "BMAL1", Gene_Symbol))
    write.csv(gene_id_symbol_map, "Gene_ID_to_Symbol_Mapping.csv",
              row.names = FALSE)
    message("Mapping built and saved for future reuse.")
  } else {
    stop("No gene_info_tcga or saved mapping CSV found! 
          Please load TCGA data_prepared object first.")
  }
} else {
  message("Using existing gene_id_symbol_map from session.")
}

res_allsites_df <- res_allsites_df %>%
  dplyr::left_join(gene_id_symbol_map, by = "Gene") %>%
  dplyr::mutate(Gene_Symbol = ifelse(is.na(Gene_Symbol), Gene, Gene_Symbol))

message("Annotation complete!")
print(head(res_allsites_df[, c("Gene", "Gene_Symbol", "log2FoldChange", "padj")], 10))

# ════════════════════════════════════════════════════════════════
# STEP 6: FILTER SIGNIFICANT GENES & CLASSIFY DIRECTION
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 6: Filtering significant genes ===")

sig_genes_allsites <- res_allsites_df %>%
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1) %>%
  dplyr::mutate(Direction = ifelse(log2FoldChange > 0,
                                   "Upregulated", "Downregulated"))

message(paste("Significant genes (padj<0.05, |log2FC|>1):",
              nrow(sig_genes_allsites)))
print(table(sig_genes_allsites$Direction))

res_allsites_df <- res_allsites_df %>%
  dplyr::mutate(
    Significance = dplyr::case_when(
      padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# ════════════════════════════════════════════════════════════════
# STEP 7: CIRCADIAN GENES — EXTRACT RESULTS
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 7: Circadian gene results ===")

circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1", "CRY2", "NR1D1", "NR1D2",
                     "GAPDH", "RORA", "RORB", "RORC")

circadian_results_allsites <- res_allsites_df %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

message("Circadian genes found in results:")
print(circadian_results_allsites[, c("Gene", "Gene_Symbol",
                                     "log2FoldChange", "pvalue", "padj",
                                     "Significance")])

# ════════════════════════════════════════════════════════════════
# STEP 8: VOLCANO PLOT — with Circadian Gene Labels
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 8: Generating Volcano Plot ===")

volcano_colors <- c("Upregulated"     = "#F44336",
                    "Downregulated"  = "#2196F3",
                    "Not Significant"= "gray70")

top_genes_label <- res_allsites_df %>%
  dplyr::filter(Significance != "Not Significant") %>%
  dplyr::arrange(padj) %>%
  head(15)

circadian_label_df <- res_allsites_df %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

p_volcano_all <- ggplot(res_allsites_df,
                        aes(x = log2FoldChange,
                            y = -log10(padj),
                            color = Significance)) +
  geom_point(alpha = 0.5, size = 1.0) +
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
  # Circadian genes — highlighted points + bold labels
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
    title    = "Volcano Plot — ALL_SITES (Tumor vs Normal)",
    subtitle = paste0("Significant genes: ", nrow(sig_genes_allsites),
                      " | Circadian genes highlighted (yellow)"),
    x        = "log2 Fold Change",
    y        = "-log10(adjusted p-value)",
    color    = "Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40")
  )

ggsave("DESeq2_VolcanoPlot_AllSites_WithSymbols.png",
       plot = p_volcano_all, width = 12, height = 9,
       dpi = 300, bg = "white")
message("Saved: DESeq2_VolcanoPlot_AllSites_WithSymbols.png")

# ════════════════════════════════════════════════════════════════
# STEP 9: MA PLOT — with Circadian Gene Labels
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 9: Generating MA Plot ===")

ma_df_all <- res_allsites_df %>%
  dplyr::filter(!is.na(baseMean) & baseMean > 0) %>%
  dplyr::mutate(Significant = ifelse(padj < 0.1, "Significant", "Not Significant"))

ma_circadian_df_all <- ma_df_all %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

p_ma_all <- ggplot(ma_df_all,
                   aes(x = baseMean, y = log2FoldChange,
                       color = Significant)) +
  geom_point(alpha = 0.4, size = 1) +
  scale_x_log10() +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  scale_color_manual(values = c("Significant"     = "#2196F3",
                                "Not Significant" = "gray60")) +
  geom_point(data = ma_circadian_df_all,
             aes(x = baseMean, y = log2FoldChange),
             color = "black", size = 3, shape = 21,
             fill = "yellow", stroke = 1) +
  ggrepel::geom_text_repel(
    data = ma_circadian_df_all,
    aes(label = Gene_Symbol),
    size = 4, fontface = "bold", color = "black",
    box.padding = 0.5, max.overlaps = 20,
    segment.color = "black", min.segment.length = 0
  ) +
  labs(
    title    = "MA Plot — ALL_SITES (Tumor vs Normal)",
    subtitle = "Circadian genes highlighted (yellow)",
    x        = "Mean of Normalized Counts (log scale)",
    y        = "log2 Fold Change",
    color    = "Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40")
  )

ggsave("DESeq2_MAplot_AllSites_WithSymbols.png",
       plot = p_ma_all, width = 11, height = 8,
       dpi = 300, bg = "white")
message("Saved: DESeq2_MAplot_AllSites_WithSymbols.png")

# ════════════════════════════════════════════════════════════════
# STEP 10: SAVE ALL RESULTS
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 10: Saving all results ===")

output_dir_deseq_all <- "DESeq2_Results_AllSites"
if (!dir.exists(output_dir_deseq_all)) dir.create(output_dir_deseq_all)

write.csv(res_allsites_df,
          file.path(output_dir_deseq_all, "AllSites_All_Genes_WithSymbols.csv"),
          row.names = FALSE)

write.csv(sig_genes_allsites,
          file.path(output_dir_deseq_all, "AllSites_Significant_DEGs_WithSymbols.csv"),
          row.names = FALSE)

write.csv(circadian_results_allsites,
          file.path(output_dir_deseq_all, "Circadian_Genes_Results_AllSites.csv"),
          row.names = FALSE)

up_genes_all <- sig_genes_allsites %>% dplyr::filter(Direction == "Upregulated")
down_genes_all <- sig_genes_allsites %>% dplyr::filter(Direction == "Downregulated")

write.csv(up_genes_all,
          file.path(output_dir_deseq_all, "AllSites_Upregulated_Genes.csv"),
          row.names = FALSE)

write.csv(down_genes_all,
          file.path(output_dir_deseq_all, "AllSites_Downregulated_Genes.csv"),
          row.names = FALSE)

norm_counts_allsites <- counts(dds_allsites, normalized = TRUE)
write.csv(norm_counts_allsites,
          file.path(output_dir_deseq_all, "AllSites_Normalized_Counts.csv"),
          row.names = TRUE)

message("\n=== ALL FILES SAVED ===")
message(paste("Folder:", output_dir_deseq_all))
message("  1. AllSites_All_Genes_WithSymbols.csv")
message("  2. AllSites_Significant_DEGs_WithSymbols.csv")
message("  3. Circadian_Genes_Results_AllSites.csv")
message("  4. AllSites_Upregulated_Genes.csv")
message("  5. AllSites_Downregulated_Genes.csv")
message("  6. AllSites_Normalized_Counts.csv")
message("  7. DESeq2_VolcanoPlot_AllSites_WithSymbols.png")
message("  8. DESeq2_MAplot_AllSites_WithSymbols.png")

# ════════════════════════════════════════════════════════════════
# FINAL SUMMARY
# ════════════════════════════════════════════════════════════════
message("\n=== FINAL DESeq2 SUMMARY (ALL_SITES) ===")
message(paste("Total genes tested      :", nrow(res_allsites_df)))
message(paste("Significant DEGs        :", nrow(sig_genes_allsites)))
message(paste("Upregulated in Tumor    :", nrow(up_genes_all)))
message(paste("Downregulated in Tumor  :", nrow(down_genes_all)))
message(paste("Circadian genes found   :", nrow(circadian_results_allsites)))
