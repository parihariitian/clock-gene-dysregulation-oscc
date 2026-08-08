# ══════════════════════════════════════════════════════════════
# STEP 0: CHECK GEO DATASET FILES — STRUCTURE INSPECTION
# ══════════════════════════════════════════════════════════════

setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")

library(tidyverse)

# ── Check GSE184616 folder ──────────────────────────────────────
message("=== GSE184616_Matrices folder contents ===")
print(list.files("GSE184616_Matrices"))

message("\n--- GSE184616 Raw Counts structure ---")
gse184616_counts <- read.csv(
  "GSE184616_Matrices/ALL_SITES_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)
message(paste("Dimensions:", nrow(gse184616_counts), "genes x",
              ncol(gse184616_counts), "samples"))
message("First 5 rows, first 5 columns:")
print(gse184616_counts[1:5, 1:5])
message("\nColumn names (samples):")
print(colnames(gse184616_counts))
message("\nRow names (genes) — first 10:")
print(head(rownames(gse184616_counts), 10))

message("\n--- GSE184616 Metadata structure ---")
gse184616_meta <- read.csv(
  "GSE184616_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)
message(paste("Dimensions:", nrow(gse184616_meta), "rows x",
              ncol(gse184616_meta), "columns"))
message("\nColumn names:")
print(colnames(gse184616_meta))
message("\nFirst 5 rows:")
print(head(gse184616_meta, 5))
message("\nCondition breakdown:")
print(table(gse184616_meta$Condition))
message("\nPrimary_Site_Group breakdown:")
print(table(gse184616_meta$Primary_Site_Group, gse184616_meta$Condition))


# ── Check GSE186775 folder ──────────────────────────────────────
message("\n\n=== GSE186775_Matrices folder contents ===")
print(list.files("GSE186775_Matrices"))

message("\n--- GSE186775 Raw Counts structure ---")
gse186775_counts <- read.csv(
  "GSE186775_Matrices/GSE186775_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)
message(paste("Dimensions:", nrow(gse186775_counts), "genes x",
              ncol(gse186775_counts), "samples"))
message("First 5 rows, first 5 columns:")
print(gse186775_counts[1:5, 1:5])
message("\nColumn names (samples):")
print(colnames(gse186775_counts))
message("\nRow names (genes) — first 10:")
print(head(rownames(gse186775_counts), 10))

message("\n--- GSE186775 Metadata structure ---")
gse186775_meta <- read.csv(
  "GSE186775_Matrices/GSE186775_Metadata.csv",
  check.names = FALSE
)
message(paste("Dimensions:", nrow(gse186775_meta), "rows x",
              ncol(gse186775_meta), "columns"))
message("\nColumn names:")
print(colnames(gse186775_meta))
message("\nFirst 5 rows:")
print(head(gse186775_meta, 5))
message("\nCondition breakdown:")
print(table(gse186775_meta$Condition))

message("\n\n=== STRUCTURE CHECK COMPLETE ===")
message("Share this output so QC + DESeq2 code can be customized correctly")







# ══════════════════════════════════════════════════════════════════
# COMPLETE QC + DESeq2 PIPELINE — GEO DATASETS
# GSE184616 (gene symbols) + GSE186775 (Ensembl IDs)
# ══════════════════════════════════════════════════════════════════

library(DESeq2)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(gridExtra)

setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")

# Circadian genes + ACTB for later volcano labeling
circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1", "CRY2", "NR1D1", "NR1D2",
                     "GAPDH", "RORA", "RORB", "RORC")
highlight_genes <- c(circadian_genes, "ACTB")

# ════════════════════════════════════════════════════════════════
# REUSABLE FUNCTION — Complete QC + DESeq2 Pipeline
# ════════════════════════════════════════════════════════════════
run_qc_deseq2_pipeline <- function(counts_raw,
                                   meta,
                                   dataset_name,
                                   sample_id_col,
                                   output_qc_dir,
                                   output_deseq_dir,
                                   id_type = "symbol") {  # "symbol" or "ensembl"
  
  message(paste("\n\n############################################"))
  message(paste("##  PROCESSING:", dataset_name))
  message(paste("############################################\n"))
  
  if (!dir.exists(output_qc_dir)) dir.create(output_qc_dir)
  if (!dir.exists(output_deseq_dir)) dir.create(output_deseq_dir)
  
  # ── Align metadata to count matrix columns ───────────────────
  meta <- meta[match(colnames(counts_raw), meta[[sample_id_col]]), ]
  message(paste("Validation (columns match metadata):",
                all(colnames(counts_raw) == meta[[sample_id_col]])))
  
  print(table(meta$Condition))
  
  # ════════════════════════════════════════════════════════════
  # STEP 1: LIBRARY SIZE CHECK
  # ════════════════════════════════════════════════════════════
  message("\n=== STEP 1: Library Size Check ===")
  
  library_sizes <- colSums(counts_raw)
  message(paste("Min library size :", format(min(library_sizes), big.mark=",")))
  message(paste("Max library size :", format(max(library_sizes), big.mark=",")))
  message(paste("Mean library size:", format(round(mean(library_sizes)), big.mark=",")))
  
  low_quality <- sum(library_sizes < 1000000)
  message(paste("Samples below 1M reads:", low_quality))
  
  lib_size_df <- data.frame(
    Sample    = names(library_sizes),
    LibSize   = library_sizes,
    Condition = meta$Condition[match(names(library_sizes), meta[[sample_id_col]])]
  )
  
  p_libsize <- ggplot(lib_size_df,
                      aes(x = reorder(Sample, LibSize), y = LibSize/1e6, fill = Condition)) +
    geom_bar(stat = "identity", width = 0.7) +
    geom_hline(yintercept = 1, color = "red", linetype = "dashed") +
    scale_fill_manual(values = c("Normal" = "#2196F3", "Tumor" = "#F44336")) +
    labs(title = paste("Library Size Per Sample —", dataset_name),
         x = "Samples", y = "Library Size (Millions)", fill = "Condition") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
          legend.position = "top", plot.title = element_text(face="bold", hjust=0.5))
  
  ggsave(file.path(output_qc_dir, paste0("QC_LibrarySize_", dataset_name, ".png")),
         p_libsize, width = 10, height = 6, dpi = 300, bg = "white")
  message(paste("Saved: QC_LibrarySize_", dataset_name, ".png"))
  
  if (low_quality == 0) message("All samples PASS library size QC ✅")
  
  # ════════════════════════════════════════════════════════════
  # STEP 2: GENE FILTERING — Custom 6-rule (same logic as TCGA/CPTAC)
  # ════════════════════════════════════════════════════════════
  message("\n=== STEP 2: Gene Filtering ===")
  
  zero_genes <- sum(rowSums(counts_raw) == 0)
  message(paste("Genes with all zero counts:", zero_genes))
  
  counts_nonzero <- counts_raw[rowSums(counts_raw) > 0, ]
  message(paste("After zero removal:", nrow(counts_nonzero), "genes"))
  
  # Remove duplicate gene IDs/symbols if any
  dup_count <- sum(duplicated(rownames(counts_nonzero)))
  if (dup_count > 0) {
    message(paste("Removing", dup_count, "duplicate gene rows..."))
    counts_nonzero <- counts_nonzero[!duplicated(rownames(counts_nonzero)), ]
  }
  
  normal_ids <- meta[[sample_id_col]][meta$Condition == "Normal"]
  tumor_ids  <- meta[[sample_id_col]][meta$Condition == "Tumor"]
  
  normal_counts <- counts_nonzero[, normal_ids, drop = FALSE]
  tumor_counts  <- counts_nonzero[, tumor_ids,  drop = FALSE]
  
  n_normal <- ncol(normal_counts)
  n_tumor  <- ncol(tumor_counts)
  message(paste("Normal samples:", n_normal, " | Tumor samples:", n_tumor))
  
  normal_above10 <- rowSums(normal_counts >= 10)
  tumor_above10  <- rowSums(tumor_counts  >= 10)
  normal_pct_above10 <- normal_above10 / n_normal * 100
  tumor_pct_above10  <- tumor_above10  / n_tumor  * 100
  
  both_expressed  <- normal_pct_above10 >= 50 & tumor_pct_above10 >= 50
  normal_specific <- normal_pct_above10 >= 50 & tumor_pct_above10 <  50
  tumor_specific  <- normal_pct_above10 <  50 & tumor_pct_above10 >= 50
  remove_gene     <- normal_pct_above10 <  50 & tumor_pct_above10 <  50
  
  keep_custom <- both_expressed | normal_specific | tumor_specific
  
  message(paste("Both Expressed :", sum(both_expressed)))
  message(paste("Normal Specific:", sum(normal_specific)))
  message(paste("Tumor Specific :", sum(tumor_specific)))
  message(paste("Removed        :", sum(remove_gene)))
  
  counts_filtered <- counts_nonzero[keep_custom, ]
  message(paste("\nFinal genes kept:", nrow(counts_filtered)))
  message(paste("Samples         :", ncol(counts_filtered)))
  
  # ════════════════════════════════════════════════════════════
  # STEP 3: VST NORMALIZATION + PCA
  # ════════════════════════════════════════════════════════════
  message("\n=== STEP 3: VST Normalization + PCA ===")
  
  counts_matrix <- as.matrix(counts_filtered)
  mode(counts_matrix) <- "integer"
  
  meta_deseq <- meta
  rownames(meta_deseq) <- meta_deseq[[sample_id_col]]
  meta_deseq <- meta_deseq[colnames(counts_matrix), ]
  meta_deseq$Condition <- as.factor(meta_deseq$Condition)
  
  dds_qc <- DESeqDataSetFromMatrix(
    countData = counts_matrix,
    colData   = meta_deseq,
    design    = ~Condition
  )
  
  vst_data <- vst(dds_qc, blind = TRUE)
  vst_matrix <- assay(vst_data)
  
  pca_result <- prcomp(t(vst_matrix), scale. = FALSE)
  pca_var <- pca_result$sdev^2
  pca_var_pct <- round(pca_var / sum(pca_var) * 100, 1)
  
  message(paste("PC1:", pca_var_pct[1], "% | PC2:", pca_var_pct[2], "%"))
  
  pca_df <- data.frame(
    PC1 = pca_result$x[, 1],
    PC2 = pca_result$x[, 2],
    Condition = meta_deseq$Condition,
    SampleID  = rownames(meta_deseq)
  )
  
  p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition)) +
    geom_point(size = 3, alpha = 0.8) +
    stat_ellipse(aes(group = Condition), level = 0.95, linewidth = 0.8) +
    scale_color_manual(values = c("Normal" = "#2196F3", "Tumor" = "#F44336")) +
    labs(title = paste("PCA —", dataset_name, "(Custom Filtered Genes)"),
         subtitle = paste0(nrow(counts_filtered), " genes"),
         x = paste0("PC1 (", pca_var_pct[1], "% variance)"),
         y = paste0("PC2 (", pca_var_pct[2], "% variance)")) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face="bold", hjust=0.5),
          plot.subtitle = element_text(hjust=0.5, color="gray40"))
  
  ggsave(file.path(output_qc_dir, paste0("QC_PCA_", dataset_name, ".png")),
         p_pca, width = 9, height = 7, dpi = 300, bg = "white")
  message(paste("Saved: QC_PCA_", dataset_name, ".png"))
  
  # ════════════════════════════════════════════════════════════
  # STEP 4: SAMPLE CORRELATION HEATMAP
  # ════════════════════════════════════════════════════════════
  message("\n=== STEP 4: Correlation Heatmap ===")
  
  sample_cors <- cor(vst_matrix, method = "pearson")
  
  annotation_col <- data.frame(
    Condition = meta_deseq$Condition,
    row.names = colnames(vst_matrix)
  )
  ann_colors <- list(Condition = c("Normal" = "#2196F3", "Tumor" = "#F44336"))
  
  tryCatch({
    png(file.path(output_qc_dir, paste0("QC_Correlation_Heatmap_", dataset_name, ".png")),
        width = 9, height = 8, units = "in", res = 300, bg = "white")
    pheatmap(sample_cors, annotation_col = annotation_col,
             annotation_colors = ann_colors,
             color = colorRampPalette(rev(brewer.pal(9, "RdYlBu")))(100),
             show_rownames = (ncol(sample_cors) <= 40),
             show_colnames = (ncol(sample_cors) <= 40),
             clustering_method = "ward.D2",
             main = paste("Sample Correlation —", dataset_name))
    dev.off()
    message("Heatmap saved.")
  }, error = function(e) { dev.off(); message(e$message) })
  
  normal_cors <- sample_cors[normal_ids, normal_ids]; diag(normal_cors) <- NA
  tumor_cors  <- sample_cors[tumor_ids,  tumor_ids];  diag(tumor_cors)  <- NA
  
  message(paste("Normal-Normal cor:", round(mean(normal_cors, na.rm=TRUE), 4)))
  message(paste("Tumor-Tumor cor  :", round(mean(tumor_cors, na.rm=TRUE), 4)))
  
  # ════════════════════════════════════════════════════════════
  # STEP 5: OUTLIER DETECTION
  # ════════════════════════════════════════════════════════════
  message("\n=== STEP 5: Outlier Detection ===")
  
  mean_sample_cors <- rowMeans(sample_cors)
  low_cor_samples <- names(mean_sample_cors[mean_sample_cors < 0.85])
  message(paste("Samples with mean correlation < 0.85:", length(low_cor_samples)))
  if (length(low_cor_samples) > 0) print(low_cor_samples)
  
  find_outliers <- function(values, names, threshold = 3) {
    mean_val <- mean(values); sd_val <- sd(values)
    names[abs(values - mean_val) > threshold * sd_val]
  }
  normal_outliers <- find_outliers(
    pca_df$PC1[pca_df$Condition == "Normal"],
    pca_df$SampleID[pca_df$Condition == "Normal"])
  tumor_outliers <- find_outliers(
    pca_df$PC1[pca_df$Condition == "Tumor"],
    pca_df$SampleID[pca_df$Condition == "Tumor"])
  message(paste("Normal outliers:", length(normal_outliers)))
  message(paste("Tumor outliers :", length(tumor_outliers)))
  
  # ════════════════════════════════════════════════════════════
  # STEP 6: SAVE QC'd RAW COUNT MATRIX + METADATA
  # ════════════════════════════════════════════════════════════
  message("\n=== STEP 6: Saving final QC'd raw count matrix ===")
  
  write.csv(counts_filtered,
            file.path(output_qc_dir, paste0(dataset_name, "_QC_Filtered_Raw_Counts.csv")),
            row.names = TRUE)
  write.csv(meta_deseq,
            file.path(output_qc_dir, paste0(dataset_name, "_QC_Filtered_Metadata.csv")),
            row.names = FALSE)
  message("QC'd matrix + metadata saved.")
  
  # ════════════════════════════════════════════════════════════
  # DESeq2 ANALYSIS
  # ════════════════════════════════════════════════════════════
  message(paste("\n=== STARTING DESeq2 —", dataset_name, "==="))
  
  dds <- DESeqDataSetFromMatrix(
    countData = counts_matrix,
    colData   = meta_deseq,
    design    = ~Condition
  )
  dds$Condition <- relevel(dds$Condition, ref = "Normal")
  message(paste("Reference level: Normal | Levels:",
                paste(levels(dds$Condition), collapse=", ")))
  
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  message(paste("After pre-filter:", nrow(dds), "genes"))
  
  message("Running DESeq2...")
  dds <- DESeq(dds)
  message("DESeq2 complete!")
  
  res <- results(dds, contrast = c("Condition", "Tumor", "Normal"))
  message("\nResults summary:")
  summary(res)
  
  if (!requireNamespace("ashr", quietly = TRUE)) install.packages("ashr")
  library(ashr)
  res_shrunk <- lfcShrink(dds, contrast = c("Condition", "Tumor", "Normal"), type = "ashr")
  
  res_df <- as.data.frame(res_shrunk)
  res_df$Gene <- rownames(res_df)
  res_df <- res_df %>% dplyr::filter(!is.na(padj))
  message(paste("Total genes tested:", nrow(res_df)))
  
  # ── Add Gene_Symbol column (depends on id_type) ───────────────
  if (id_type == "symbol") {
    # Row names are already gene symbols
    res_df$Gene_Symbol <- res_df$Gene
  } else {
    # Row names are Ensembl IDs — map to symbols
    if (!exists("gene_id_symbol_map")) {
      if (file.exists("Gene_ID_to_Symbol_Mapping.csv")) {
        gene_id_symbol_map <<- read.csv("Gene_ID_to_Symbol_Mapping.csv")
      } else {
        stop("gene_id_symbol_map not found! Run TCGA mapping step first 
              or provide Gene_ID_to_Symbol_Mapping.csv")
      }
    }
    res_df <- res_df %>%
      dplyr::left_join(gene_id_symbol_map, by = "Gene") %>%
      dplyr::mutate(Gene_Symbol = ifelse(is.na(Gene_Symbol), Gene, Gene_Symbol))
  }
  
  # ── Significance classification ───────────────────────────────
  sig_genes <- res_df %>%
    dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1) %>%
    dplyr::mutate(Direction = ifelse(log2FoldChange > 0, "Upregulated", "Downregulated"))
  
  message(paste("Significant DEGs:", nrow(sig_genes)))
  print(table(sig_genes$Direction))
  
  res_df <- res_df %>%
    dplyr::mutate(
      Significance = dplyr::case_when(
        padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
        padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
        TRUE ~ "Not Significant"
      )
    )
  
  # ── Circadian genes + ACTB results ─────────────────────────────
  highlight_results <- res_df %>% dplyr::filter(Gene_Symbol %in% highlight_genes)
  message(paste("\nCircadian/ACTB genes found:", nrow(highlight_results)))
  print(highlight_results[, c("Gene", "Gene_Symbol", "log2FoldChange", "padj", "Significance")])
  
  # ── Volcano Plot ─────────────────────────────────────────────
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
    labs(title = paste("Volcano Plot —", dataset_name, "(Tumor vs Normal)"),
         subtitle = paste0("Significant genes: ", nrow(sig_genes),
                           " | Yellow=Circadian, Green diamond=ACTB"),
         x = "log2 Fold Change", y = "-log10(adjusted p-value)", color = "Status") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size=14, face="bold", hjust=0.5),
          plot.subtitle = element_text(size=11, hjust=0.5, color="gray40"))
  
  ggsave(file.path(output_deseq_dir, paste0("DESeq2_VolcanoPlot_", dataset_name, ".png")),
         p_volcano, width = 12, height = 9, dpi = 300, bg = "white")
  message(paste("Saved: DESeq2_VolcanoPlot_", dataset_name, ".png"))
  
  # ── MA Plot ──────────────────────────────────────────────────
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
    labs(title = paste("MA Plot —", dataset_name, "(Tumor vs Normal)"),
         subtitle = "Circadian genes + ACTB highlighted",
         x = "Mean of Normalized Counts (log scale)", y = "log2 Fold Change",
         color = "Status") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(size=14, face="bold", hjust=0.5),
          plot.subtitle = element_text(size=11, hjust=0.5, color="gray40"))
  
  ggsave(file.path(output_deseq_dir, paste0("DESeq2_MAplot_", dataset_name, ".png")),
         p_ma, width = 11, height = 8, dpi = 300, bg = "white")
  message(paste("Saved: DESeq2_MAplot_", dataset_name, ".png"))
  
  # ── Save all result CSVs ────────────────────────────────────────
  write.csv(res_df, file.path(output_deseq_dir, paste0(dataset_name, "_All_Genes_WithSymbols.csv")), row.names = FALSE)
  write.csv(sig_genes, file.path(output_deseq_dir, paste0(dataset_name, "_Significant_DEGs.csv")), row.names = FALSE)
  write.csv(highlight_results, file.path(output_deseq_dir, paste0(dataset_name, "_Circadian_ACTB_Results.csv")), row.names = FALSE)
  
  up_genes <- sig_genes %>% dplyr::filter(Direction == "Upregulated")
  down_genes <- sig_genes %>% dplyr::filter(Direction == "Downregulated")
  write.csv(up_genes, file.path(output_deseq_dir, paste0(dataset_name, "_Upregulated_Genes.csv")), row.names = FALSE)
  write.csv(down_genes, file.path(output_deseq_dir, paste0(dataset_name, "_Downregulated_Genes.csv")), row.names = FALSE)
  
  norm_counts <- counts(dds, normalized = TRUE)
  write.csv(norm_counts, file.path(output_deseq_dir, paste0(dataset_name, "_Normalized_Counts.csv")), row.names = TRUE)
  
  message(paste("\n=== ALL FILES SAVED FOR", dataset_name, "==="))
  message(paste("QC folder    :", output_qc_dir))
  message(paste("DESeq2 folder:", output_deseq_dir))
  
  message(paste("\n=== FINAL SUMMARY —", dataset_name, "==="))
  message(paste("QC'd genes (custom filter):", nrow(counts_filtered)))
  message(paste("Total genes tested        :", nrow(res_df)))
  message(paste("Significant DEGs          :", nrow(sig_genes)))
  message(paste("Upregulated in Tumor      :", nrow(up_genes)))
  message(paste("Downregulated in Tumor    :", nrow(down_genes)))
  message(paste("Circadian/ACTB genes found:", nrow(highlight_results)))
  
  return(list(res_df = res_df, sig_genes = sig_genes,
              counts_filtered = counts_filtered, dds = dds))
}

# ════════════════════════════════════════════════════════════════
# RUN FOR GSE184616 (gene symbols, Sample_ID column)
# ════════════════════════════════════════════════════════════════
gse184616_counts <- read.csv(
  "GSE184616_Matrices/ALL_SITES_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)
gse184616_meta <- read.csv(
  "GSE184616_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)

result_gse184616 <- run_qc_deseq2_pipeline(
  counts_raw       = gse184616_counts,
  meta             = gse184616_meta,
  dataset_name     = "GSE184616",
  sample_id_col    = "Sample_ID",
  output_qc_dir    = "GSE184616_QC_Results",
  output_deseq_dir = "GSE184616_DESeq2_Results",
  id_type          = "symbol"
)

# ════════════════════════════════════════════════════════════════
# RUN FOR GSE186775 (Ensembl IDs, Sample_ID column)
# ════════════════════════════════════════════════════════════════
gse186775_counts <- read.csv(
  "GSE186775_Matrices/GSE186775_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)
gse186775_meta <- read.csv(
  "GSE186775_Matrices/GSE186775_Metadata.csv",
  check.names = FALSE
)

result_gse186775 <- run_qc_deseq2_pipeline(
  counts_raw       = gse186775_counts,
  meta             = gse186775_meta,
  dataset_name     = "GSE186775",
  sample_id_col    = "Sample_ID",
  output_qc_dir    = "GSE186775_QC_Results",
  output_deseq_dir = "GSE186775_DESeq2_Results",
  id_type          = "ensembl"
)

message("\n\n############################################")
message("##  BOTH GEO DATASETS COMPLETE — QC + DESeq2")
message("############################################")