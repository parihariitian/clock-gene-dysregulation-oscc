# ══════════════════════════════════════════════════════════════════
# COMPLETE DESeq2 — REMAINING TCGA-HNSC SITES
# (Tongue already done separately)
#
# Sites WITH adequate own Normal → use their own Normal:
#   Floor_of_Mouth (4N/47T), Other_and_ill_defined (13N/63T)
#
# Sites WITH 0/1 Normal → use Pan-Oral Normal (pooled, n=29):
#   Cheek_Mucosa (0N), Gum (0N), Lip (0N), Palate (0N), 
#   Mouth_NOS (1N)
# ══════════════════════════════════════════════════════════════════

library(DESeq2)
library(tidyverse)
library(ggplot2)
library(ggrepel)

setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")

circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1", "CRY2", "NR1D1", "NR1D2",
                     "GAPDH", "RORA", "RORB", "RORC")
highlight_genes <- c(circadian_genes, "ACTB")

# ── Ensure gene_id_symbol_map is available ──────────────────────
if (!exists("gene_id_symbol_map")) {
  if (file.exists("Gene_ID_to_Symbol_Mapping.csv")) {
    gene_id_symbol_map <- read.csv("Gene_ID_to_Symbol_Mapping.csv")
    message("Loaded gene_id_symbol_map from saved CSV.")
  } else {
    stop("gene_id_symbol_map not found! Please run mapping step first.")
  }
}

# ── Load Pan-Oral Normal reference (from ALL_SITES, n=29) ───────
message("Loading Pan-Oral Normal reference samples...")

all_meta <- read.csv(
  "OSCC_Custom_Filtered_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)
all_counts <- read.csv(
  "OSCC_Custom_Filtered_Matrices/ALL_SITES_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)

pan_normal_barcodes <- all_meta$barcode[all_meta$Condition == "Normal"]
pan_normal_counts <- all_counts[, pan_normal_barcodes]
pan_normal_meta <- all_meta[all_meta$barcode %in% pan_normal_barcodes, ]

message(paste("Pan-Oral Normal reference:", ncol(pan_normal_counts), "samples"))
print(table(pan_normal_meta$Primary_Site_Group))


# ════════════════════════════════════════════════════════════════
# FUNCTION 1 — DESeq2 with SITE'S OWN Normal samples
# (For: Floor_of_Mouth, Other_and_ill_defined)
# ════════════════════════════════════════════════════════════════
run_deseq2_own_normal <- function(site_name) {
  
  message(paste("\n\n########################################"))
  message(paste("## ", site_name, " — Using OWN Normal samples"))
  message(paste("########################################\n"))
  
  output_dir <- paste0("DESeq2_Results_", site_name)
  if (!dir.exists(output_dir)) dir.create(output_dir)
  
  # ── Load site data ──────────────────────────────────────────
  site_counts <- read.csv(
    paste0("OSCC_Custom_Filtered_Matrices/", site_name, "_Raw_Counts.csv"),
    row.names = 1, check.names = FALSE
  )
  site_meta <- read.csv(
    paste0("OSCC_Custom_Filtered_Matrices/", site_name, "_Metadata.csv"),
    check.names = FALSE
  )
  
  message(paste("Samples:", nrow(site_meta)))
  print(table(site_meta$Condition))
  
  site_counts <- site_counts[, site_meta$barcode]
  message(paste("Validation:", all(colnames(site_counts) == site_meta$barcode)))
  
  counts_matrix <- as.matrix(site_counts)
  mode(counts_matrix) <- "integer"
  rownames(site_meta) <- site_meta$barcode
  
  # ── DESeq2 pipeline ──────────────────────────────────────────
  dds <- DESeqDataSetFromMatrix(
    countData = counts_matrix, colData = site_meta, design = ~Condition
  )
  dds$Condition <- relevel(dds$Condition, ref = "Normal")
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  message(paste("Genes after pre-filter:", nrow(dds)))
  
  message("Running DESeq2...")
  dds <- DESeq(dds)
  
  res <- results(dds, contrast = c("Condition", "Tumor", "Normal"))
  summary(res)
  
  library(ashr)
  res_shrunk <- lfcShrink(dds, contrast = c("Condition", "Tumor", "Normal"), type = "ashr")
  
  res_df <- as.data.frame(res_shrunk)
  res_df$Gene <- rownames(res_df)
  res_df <- res_df %>% dplyr::filter(!is.na(padj))
  
  res_df <- res_df %>%
    dplyr::left_join(gene_id_symbol_map, by = "Gene") %>%
    dplyr::mutate(Gene_Symbol = ifelse(is.na(Gene_Symbol), Gene, Gene_Symbol))
  
  sig_genes <- res_df %>%
    dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1) %>%
    dplyr::mutate(Direction = ifelse(log2FoldChange > 0, "Upregulated", "Downregulated"))
  
  res_df <- res_df %>%
    dplyr::mutate(Significance = dplyr::case_when(
      padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    ))
  
  message(paste("Total genes tested:", nrow(res_df)))
  message(paste("Significant DEGs  :", nrow(sig_genes)))
  print(table(sig_genes$Direction))
  
  highlight_results <- res_df %>% dplyr::filter(Gene_Symbol %in% highlight_genes)
  message("\nCircadian/ACTB genes:")
  print(highlight_results[, c("Gene_Symbol", "log2FoldChange", "padj", "Significance")])
  
  # ── Plots ────────────────────────────────────────────────────
  make_plots_and_save(res_df, sig_genes, highlight_results, site_name, output_dir, dds)
  
  return(list(res_df = res_df, sig_genes = sig_genes))
}


# ════════════════════════════════════════════════════════════════
# FUNCTION 2 — DESeq2 with PAN-ORAL Normal samples (Solution 4)
# (For: Cheek_Mucosa, Gum, Lip, Palate, Mouth_NOS)
# ════════════════════════════════════════════════════════════════
run_deseq2_pan_normal <- function(site_name) {
  
  message(paste("\n\n########################################"))
  message(paste("## ", site_name, " — Using PAN-ORAL Normal (Solution 4)"))
  message(paste("########################################\n"))
  
  output_dir <- paste0("DESeq2_Results_", site_name)
  if (!dir.exists(output_dir)) dir.create(output_dir)
  
  # ── Load site TUMOR-only data ──────────────────────────────
  site_counts_raw <- read.csv(
    paste0("OSCC_Custom_Filtered_Matrices/", site_name, "_Raw_Counts.csv"),
    row.names = 1, check.names = FALSE
  )
  site_meta_raw <- read.csv(
    paste0("OSCC_Custom_Filtered_Matrices/", site_name, "_Metadata.csv"),
    check.names = FALSE
  )
  
  # Keep only Tumor samples from this site (ignore the 0/1 normal if present)
  tumor_barcodes <- site_meta_raw$barcode[site_meta_raw$Condition == "Tumor"]
  site_tumor_counts <- site_counts_raw[, tumor_barcodes, drop = FALSE]
  site_tumor_meta <- site_meta_raw[site_meta_raw$Condition == "Tumor", ]
  
  message(paste(site_name, "Tumor samples:", ncol(site_tumor_counts)))
  
  # ── Combine with Pan-Oral Normal ────────────────────────────
  common_genes <- intersect(rownames(site_tumor_counts), rownames(pan_normal_counts))
  message(paste("Common genes:", length(common_genes)))
  
  combined_counts <- cbind(
    site_tumor_counts[common_genes, ],
    pan_normal_counts[common_genes, ]
  )
  
  combined_meta <- data.frame(
    barcode   = colnames(combined_counts),
    Condition = c(rep("Tumor", ncol(site_tumor_counts)),
                  rep("Normal", ncol(pan_normal_counts))),
    Source    = c(rep(paste0(site_name, "_TCGA"), ncol(site_tumor_counts)),
                  rep("Pan_Oral_Normal_TCGA", ncol(pan_normal_counts)))
  )
  
  message(paste("Combined dataset:", ncol(combined_counts), "samples"))
  print(table(combined_meta$Condition))
  
  counts_matrix <- as.matrix(combined_counts)
  mode(counts_matrix) <- "integer"
  rownames(combined_meta) <- combined_meta$barcode
  combined_meta <- combined_meta[colnames(counts_matrix), ]
  
  # ── DESeq2 pipeline ──────────────────────────────────────────
  dds <- DESeqDataSetFromMatrix(
    countData = counts_matrix, colData = combined_meta, design = ~Condition
  )
  dds$Condition <- relevel(dds$Condition, ref = "Normal")
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  message(paste("Genes after pre-filter:", nrow(dds)))
  
  message("Running DESeq2...")
  dds <- DESeq(dds)
  
  res <- results(dds, contrast = c("Condition", "Tumor", "Normal"))
  summary(res)
  
  library(ashr)
  res_shrunk <- lfcShrink(dds, contrast = c("Condition", "Tumor", "Normal"), type = "ashr")
  
  res_df <- as.data.frame(res_shrunk)
  res_df$Gene <- rownames(res_df)
  res_df <- res_df %>% dplyr::filter(!is.na(padj))
  
  res_df <- res_df %>%
    dplyr::left_join(gene_id_symbol_map, by = "Gene") %>%
    dplyr::mutate(Gene_Symbol = ifelse(is.na(Gene_Symbol), Gene, Gene_Symbol))
  
  sig_genes <- res_df %>%
    dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1) %>%
    dplyr::mutate(Direction = ifelse(log2FoldChange > 0, "Upregulated", "Downregulated"))
  
  res_df <- res_df %>%
    dplyr::mutate(Significance = dplyr::case_when(
      padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    ))
  
  message(paste("Total genes tested:", nrow(res_df)))
  message(paste("Significant DEGs  :", nrow(sig_genes)))
  print(table(sig_genes$Direction))
  
  highlight_results <- res_df %>% dplyr::filter(Gene_Symbol %in% highlight_genes)
  message("\nCircadian/ACTB genes:")
  print(highlight_results[, c("Gene_Symbol", "log2FoldChange", "padj", "Significance")])
  
  # ── Plots ────────────────────────────────────────────────────
  make_plots_and_save(res_df, sig_genes, highlight_results,
                      paste0(site_name, "_vs_PanOralNormal"), output_dir, dds)
  
  return(list(res_df = res_df, sig_genes = sig_genes))
}


# ════════════════════════════════════════════════════════════════
# SHARED HELPER — Generate Volcano + MA Plot + Save CSVs
# ════════════════════════════════════════════════════════════════
make_plots_and_save <- function(res_df, sig_genes, highlight_results,
                                plot_name, output_dir, dds) {
  
  volcano_colors <- c("Upregulated" = "#F44336", "Downregulated" = "#2196F3",
                      "Not Significant" = "gray70")
  
  top_genes_label <- res_df %>%
    dplyr::filter(Significance != "Not Significant") %>%
    dplyr::arrange(padj) %>% head(15)
  
  highlight_df <- highlight_results %>%
    dplyr::mutate(Gene_Group = ifelse(Gene_Symbol == "ACTB",
                                      "Housekeeping (ACTB)", "Circadian"))
  
  p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj),
                                  color = Significance)) +
    geom_point(alpha = 0.5, size = 1.0) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
    scale_color_manual(values = volcano_colors) +
    ggrepel::geom_text_repel(data = top_genes_label, aes(label = Gene_Symbol),
                             size = 3, color = "gray30", max.overlaps = 20,
                             segment.color = "gray50") +
    geom_point(data = highlight_df %>% dplyr::filter(Gene_Group == "Circadian"),
               aes(x = log2FoldChange, y = -log10(padj)),
               color = "black", size = 3, shape = 21, fill = "yellow", stroke = 1) +
    geom_point(data = highlight_df %>% dplyr::filter(Gene_Group == "Housekeeping (ACTB)"),
               aes(x = log2FoldChange, y = -log10(padj)),
               color = "black", size = 3.5, shape = 23, fill = "limegreen", stroke = 1.2) +
    ggrepel::geom_text_repel(data = highlight_df, aes(label = Gene_Symbol),
                             size = 4, fontface = "bold", color = "black",
                             box.padding = 0.5, max.overlaps = 25,
                             segment.color = "black", min.segment.length = 0) +
    labs(title = paste("Volcano Plot —", plot_name, "(Tumor vs Normal)"),
         subtitle = paste0("Significant genes: ", nrow(sig_genes),
                           " | Yellow=Circadian, Green diamond=ACTB"),
         x = "log2 Fold Change", y = "-log10(adjusted p-value)", color = "Status") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size=14, face="bold", hjust=0.5),
          plot.subtitle = element_text(size=11, hjust=0.5, color="gray40"))
  
  ggsave(file.path(output_dir, paste0("DESeq2_VolcanoPlot_", plot_name, ".png")),
         p_volcano, width = 12, height = 9, dpi = 300, bg = "white")
  message(paste("Saved Volcano:", plot_name))
  
  ma_df <- res_df %>% dplyr::filter(!is.na(baseMean) & baseMean > 0) %>%
    dplyr::mutate(Significant = ifelse(padj < 0.1, "Significant", "Not Significant"))
  ma_highlight_df <- ma_df %>% dplyr::filter(Gene_Symbol %in% highlight_genes)
  
  p_ma <- ggplot(ma_df, aes(x = baseMean, y = log2FoldChange, color = Significant)) +
    geom_point(alpha = 0.4, size = 1) +
    scale_x_log10() +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
    scale_color_manual(values = c("Significant" = "#2196F3", "Not Significant" = "gray60")) +
    geom_point(data = ma_highlight_df, aes(x = baseMean, y = log2FoldChange),
               color = "black", size = 3, shape = 21, fill = "yellow", stroke = 1) +
    ggrepel::geom_text_repel(data = ma_highlight_df, aes(label = Gene_Symbol),
                             size = 4, fontface = "bold", color = "black",
                             box.padding = 0.5, max.overlaps = 20,
                             segment.color = "black", min.segment.length = 0) +
    labs(title = paste("MA Plot —", plot_name, "(Tumor vs Normal)"),
         subtitle = "Circadian genes + ACTB highlighted",
         x = "Mean of Normalized Counts (log scale)", y = "log2 Fold Change",
         color = "Status") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size=14, face="bold", hjust=0.5),
          plot.subtitle = element_text(size=11, hjust=0.5, color="gray40"))
  
  ggsave(file.path(output_dir, paste0("DESeq2_MAplot_", plot_name, ".png")),
         p_ma, width = 11, height = 8, dpi = 300, bg = "white")
  message(paste("Saved MA Plot:", plot_name))
  
  write.csv(res_df, file.path(output_dir, paste0(plot_name, "_All_Genes_WithSymbols.csv")), row.names = FALSE)
  write.csv(sig_genes, file.path(output_dir, paste0(plot_name, "_Significant_DEGs.csv")), row.names = FALSE)
  write.csv(highlight_results, file.path(output_dir, paste0(plot_name, "_Circadian_ACTB_Results.csv")), row.names = FALSE)
  
  up_g <- sig_genes %>% dplyr::filter(Direction == "Upregulated")
  down_g <- sig_genes %>% dplyr::filter(Direction == "Downregulated")
  write.csv(up_g, file.path(output_dir, paste0(plot_name, "_Upregulated_Genes.csv")), row.names = FALSE)
  write.csv(down_g, file.path(output_dir, paste0(plot_name, "_Downregulated_Genes.csv")), row.names = FALSE)
  
  norm_counts <- counts(dds, normalized = TRUE)
  write.csv(norm_counts, file.path(output_dir, paste0(plot_name, "_Normalized_Counts.csv")), row.names = TRUE)
  
  message(paste("\nUp:", nrow(up_g), "| Down:", nrow(down_g)))
}


# ════════════════════════════════════════════════════════════════
# RUN ALL REMAINING SITES
# ════════════════════════════════════════════════════════════════

# ── Sites with OWN Normal (use Function 1) ──────────────────────
result_floor_of_mouth <- run_deseq2_own_normal("FloorofMouth")
result_other_ill_def  <- run_deseq2_own_normal("Otherandilldefined")

# ── Sites with 0/1 Normal — use Pan-Oral Normal (Function 2) ────
result_cheek_mucosa <- run_deseq2_pan_normal("CheekMucosa")
result_gum          <- run_deseq2_pan_normal("Gum")
result_lip           <- run_deseq2_pan_normal("Lip")
result_palate        <- run_deseq2_pan_normal("Palate")
result_mouth_nos     <- run_deseq2_pan_normal("MouthNOS")

message("\n\n############################################")
message("##  ALL REMAINING TCGA SITES — DESeq2 COMPLETE")
message("############################################")

message("\n=== OVERALL SUMMARY ===")
message(paste("Floor_of_Mouth (own normal)         : Sig DEGs =", nrow(result_floor_of_mouth$sig_genes)))
message(paste("Other_and_ill_defined (own normal)  : Sig DEGs =", nrow(result_other_ill_def$sig_genes)))
message(paste("Cheek_Mucosa (Pan-Oral Normal)       : Sig DEGs =", nrow(result_cheek_mucosa$sig_genes)))
message(paste("Gum (Pan-Oral Normal)                : Sig DEGs =", nrow(result_gum$sig_genes)))
message(paste("Lip (Pan-Oral Normal)                : Sig DEGs =", nrow(result_lip$sig_genes)))
message(paste("Palate (Pan-Oral Normal)             : Sig DEGs =", nrow(result_palate$sig_genes)))
message(paste("Mouth_NOS (Pan-Oral Normal)          : Sig DEGs =", nrow(result_mouth_nos$sig_genes)))