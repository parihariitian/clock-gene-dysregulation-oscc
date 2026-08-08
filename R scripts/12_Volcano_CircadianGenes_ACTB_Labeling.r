# ══════════════════════════════════════════════════════════════
# VOLCANO PLOT FROM SAVED DESeq2 RESULTS CSV
# (TCGA ALL_SITES, TCGA Tongue, CPTAC-3 ALL_SITES, CPTAC-3 Tongue)
# Labels: Circadian genes + ACTB
# ══════════════════════════════════════════════════════════════

library(tidyverse)
library(ggplot2)
library(ggrepel)

# ── Genes to highlight in every plot ────────────────────────────
circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1", "CRY2", "NR1D1", "NR1D2",
                     "GAPDH", "RORA", "RORB", "RORC")

highlight_genes <- c(circadian_genes, "ACTB")

# ════════════════════════════════════════════════════════════════
# FUNCTION — Make Volcano Plot from any saved CSV
# ════════════════════════════════════════════════════════════════
make_volcano_from_csv <- function(csv_path,
                                  plot_title,
                                  output_png,
                                  gene_col = "Gene_Symbol",
                                  log2fc_col = "log2FoldChange",
                                  padj_col = "padj") {
  
  message(paste("\n=== Processing:", csv_path, "==="))
  
  # ── Load CSV ───────────────────────────────────────────────
  df <- read.csv(csv_path, check.names = FALSE)
  
  message(paste("Total rows loaded:", nrow(df)))
  message("Columns available:")
  print(colnames(df))
  
  # ── Standardize column names (in case naming differs) ──────
  if (!gene_col %in% colnames(df)) {
    stop(paste("Column", gene_col, "not found! Available columns:",
               paste(colnames(df), collapse=", ")))
  }
  if (!log2fc_col %in% colnames(df)) {
    stop(paste("Column", log2fc_col, "not found!"))
  }
  if (!padj_col %in% colnames(df)) {
    stop(paste("Column", padj_col, "not found!"))
  }
  
  df <- df %>%
    dplyr::rename(
      Gene_Symbol    = !!gene_col,
      log2FoldChange = !!log2fc_col,
      padj           = !!padj_col
    ) %>%
    dplyr::filter(!is.na(padj))
  
  # ── Classify Significance ───────────────────────────────────
  df <- df %>%
    dplyr::mutate(
      Significance = dplyr::case_when(
        padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
        padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
        TRUE ~ "Not Significant"
      )
    )
  
  message(paste("Total genes tested:", nrow(df)))
  message("Significance breakdown:")
  print(table(df$Significance))
  
  # ── Top significant genes (general labels, gray) ────────────
  top_genes_label <- df %>%
    dplyr::filter(Significance != "Not Significant") %>%
    dplyr::arrange(padj) %>%
    head(15)
  
  # ── Circadian genes + ACTB (highlighted labels) ─────────────
  highlight_df <- df %>%
    dplyr::filter(Gene_Symbol %in% highlight_genes) %>%
    dplyr::mutate(
      Gene_Group = ifelse(Gene_Symbol == "ACTB",
                          "Housekeeping (ACTB)", "Circadian")
    )
  
  message(paste("\nHighlighted genes found:", nrow(highlight_df)))
  print(highlight_df[, c("Gene_Symbol", "log2FoldChange",
                         "padj", "Significance")])
  
  # ── Build Volcano Plot ────────────────────────────────────────
  volcano_colors <- c("Upregulated"     = "#F44336",
                      "Downregulated"  = "#2196F3",
                      "Not Significant"= "gray70")
  
  p <- ggplot(df, aes(x = log2FoldChange, y = -log10(padj),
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
      max.overlaps = 20, segment.color = "gray50"
    ) +
    # Circadian genes — yellow highlighted points
    geom_point(data = highlight_df %>%
                 dplyr::filter(Gene_Group == "Circadian"),
               aes(x = log2FoldChange, y = -log10(padj)),
               color = "black", size = 3, shape = 21,
               fill = "yellow", stroke = 1) +
    # ACTB — green diamond, distinct shape
    geom_point(data = highlight_df %>%
                 dplyr::filter(Gene_Group == "Housekeeping (ACTB)"),
               aes(x = log2FoldChange, y = -log10(padj)),
               color = "black", size = 3.5, shape = 23,
               fill = "limegreen", stroke = 1.2) +
    ggrepel::geom_text_repel(
      data = highlight_df,
      aes(label = Gene_Symbol),
      size = 4, fontface = "bold", color = "black",
      box.padding = 0.5, max.overlaps = 25,
      segment.color = "black", min.segment.length = 0
    ) +
    labs(
      title    = plot_title,
      subtitle = paste0("Significant genes: ",
                        sum(df$Significance != "Not Significant"),
                        " | Yellow=Circadian, Green diamond=ACTB"),
      x        = "log2 Fold Change",
      y        = "-log10(adjusted p-value)",
      color    = "Status"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40")
    )
  
  ggsave(output_png, plot = p, width = 12, height = 9,
         dpi = 300, bg = "white")
  message(paste("Saved:", output_png))
  
  return(df)
}

# ════════════════════════════════════════════════════════════════
# CALL FUNCTION FOR EACH OF YOUR 4 SAVED RESULT FILES
# ════════════════════════════════════════════════════════════════
# Update these paths to match your actual saved CSV files

# 1 — TCGA ALL_SITES
result_tcga_allsites <- make_volcano_from_csv(
  csv_path    = "DESeq2_Results_AllSites/AllSites_All_Genes_WithSymbols.csv",
  plot_title  = "Volcano Plot — TCGA ALL_SITES (Tumor vs Normal)",
  output_png  = "Volcano_TCGA_AllSites_Labeled.png"
)

# 2 — TCGA Tongue
result_tcga_tongue <- make_volcano_from_csv(
  csv_path    = "DESeq2_Results_Tongue/Tongue_All_Genes_WithSymbols.csv",
  plot_title  = "Volcano Plot — TCGA Tongue (Tumor vs Normal)",
  output_png  = "Volcano_TCGA_Tongue_Labeled.png"
)

# 3 — CPTAC-3 ALL_SITES
result_cptac_allsites <- make_volcano_from_csv(
  csv_path    = "CPTAC3-DEseq2_ALL-sites/DESeq2_Results_CPTAC3/CPTAC3_All_Genes_WithSymbols.csv",
  plot_title  = "Volcano Plot — CPTAC-3 ALL_SITES (Tumor vs Normal)",
  output_png  = "Volcano_CPTAC3_AllSites_Labeled.png"
)

# 4 — CPTAC-3 Tongue (update path/filename as per your actual saved file)
result_cptac_tongue <- make_volcano_from_csv(
  csv_path    = "DESeq2_Results_CPTAC3_tongue/CPTAC3_Tongue_All_Genes_WithSymbols.csv",
  plot_title  = "Volcano Plot — CPTAC-3 Tongue (Tumor vs Normal)",
  output_png  = "Volcano_CPTAC3_Tongue_Labeled.png"
)

message("\n=== ALL 4 VOLCANO PLOTS GENERATED ===")