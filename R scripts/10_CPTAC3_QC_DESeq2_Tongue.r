setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/DESeq2 results/CPTAC3-DEseq2")

library(edgeR)

count_file <- "C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix/CPTAC-3_Oral_Matrices/Tongue_Raw_Counts.csv"

counts <- read.csv(
  count_file,
  check.names = FALSE
)

cat("\nRaw Count Matrix Loaded\n")
cat("Genes   :", nrow(counts), "\n")
cat("Samples :", ncol(counts), "\n")

# ==========================================================
# STEP 2: READ METADATA
# ==========================================================

metadata_file <- "C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix/CPTAC-3_Oral_Matrices/Tongue_Metadata.csv"

metadata <- read.csv(
  metadata_file,
  row.names = 1
)

cat("\nMetadata Loaded\n")
cat("Samples :", nrow(metadata), "\n")


message("\nLoading cptac  data...")

# Load count matrix
cptac_counts_raw <- read.csv(
  "C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix/CPTAC-3_Oral_Matrices/Tongue_Raw_Counts.csv",
  check.names = FALSE
)


# Load metadata
cptac_metadata <- read.csv(
  "C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix/CPTAC-3_Oral_Matrices/Tongue_Metadata.csv",
  check.names = FALSE
)






# ══════════════════════════════════════════════════════════════════
# COMPLETE QC + DESeq2 PIPELINE — CPTAC-3 (Oral Cavity)
# ══════════════════════════════════════════════════════════════════

library(DESeq2)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(gridExtra)


# ════════════════════════════════════════════════════════════════
# STEP 0: LOAD CPTAC-3 DATA
# ════════════════════════════════════════════════════════════════
message("=== STEP 0: Loading CPTAC-3 data ===")

cptac_counts_raw <- read.csv(
  "C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix/CPTAC-3_Oral_Matrices/ALL_SITES_Raw_Counts.csv",
  check.names = FALSE
)

cptac_meta <- read.csv(
  "C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix/CPTAC-3_Oral_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)


message(paste("Raw count matrix:", nrow(cptac_counts_raw),
              "genes x", ncol(cptac_counts_raw), "samples"))
message(paste("Metadata rows:", nrow(cptac_meta)))
print(table(cptac_meta$Condition))
print(table(cptac_meta$Primary_Site_Group, cptac_meta$Condition))

# Fix duplicate gene IDs if any (same issue as TCGA)
dup_count <- sum(duplicated(rownames(cptac_counts_raw)))
message(paste("\nDuplicate gene IDs:", dup_count))
if (dup_count > 0) {
  cptac_counts_raw <- cptac_counts_raw[!duplicated(rownames(cptac_counts_raw)), ]
  message(paste("After removing duplicates:", nrow(cptac_counts_raw), "genes"))
  
}

gene_col <- cptac_counts_raw[, 1]  # pehla column

# Kitne duplicates hain?
sum(duplicated(gene_col))

# Kaunse genes duplicate hain?
gene_col[duplicated(gene_col)]
# Dekho duplicate rows mein kya difference hai
par_check <- cptac_counts_raw[cptac_counts_raw[,1] == "ENSG00000182378", ]
print(par_check[, 1:3])  # gene ID aur pehle 2 samples dekho

gene_col_name <- colnames(cptac_counts_raw)[1]
message(paste("Gene ID column:", gene_col_name))

# Step 2: PAR_Y genes specifically remove karo
# Yeh genes X chromosome wali entry rakhte hain, Y wali hatate hain
dup_count <- sum(duplicated(cptac_counts_raw[, 1]))
message(paste("Duplicate gene IDs:", dup_count))  # 18 aayega

# Step 3: First occurrence rakho (X chromosome), duplicate hatao (Y chromosome)
cptac_counts_raw <- cptac_counts_raw[!duplicated(cptac_counts_raw[, 1]), ]
message(paste("After removing PAR_Y duplicates:", nrow(cptac_counts_raw), "genes"))

# Step 4: Rownames set karo
rownames(cptac_counts_raw) <- cptac_counts_raw[, 1]
cptac_counts_raw <- cptac_counts_raw[, -1]

# Step 5: Verify
message(paste("Final matrix:", nrow(cptac_counts_raw),
              "genes x", ncol(cptac_counts_raw), "samples"))
rownames(cptac_counts_raw)[1:5]

# ════════════════════════════════════════════════════════════════
# STEP 1: LIBRARY SIZE CHECK
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 1: Library Size Check ===")

library_sizes <- colSums(cptac_counts_raw)

message(paste("Min library size :", format(min(library_sizes), big.mark=",")))
message(paste("Max library size :", format(max(library_sizes), big.mark=",")))
message(paste("Mean library size:", format(round(mean(library_sizes)), big.mark=",")))

low_quality <- sum(library_sizes < 1000000)
message(paste("Samples below 1M reads:", low_quality))

lib_size_df <- data.frame(
  Sample    = names(library_sizes),
  LibSize   = library_sizes,
  Condition = cptac_meta$Condition[match(names(library_sizes), cptac_meta$barcode)]
)
below_1M <- library_sizes[library_sizes < 1e6]
print(below_1M)
p_libsize <- ggplot(lib_size_df,
                    aes(x = reorder(Sample, LibSize), y = LibSize/1e6, fill = Condition)) +
  geom_bar(stat = "identity", width = 1) +
  geom_hline(yintercept = 1, color = "red", linetype = "dashed") +
  scale_fill_manual(values = c("Normal" = "#2196F3", "Tumor" = "#F44336")) +
  labs(title = "Library Size Per Sample — CPTAC-3",
       x = "Samples", y = "Library Size (Millions)", fill = "Condition") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "top", plot.title = element_text(face="bold", hjust=0.5))

ggsave("QC_LibrarySize_CPTAC3.png", p_libsize, width = 10, height = 6, dpi = 300, bg = "white")
message("Saved: QC_LibrarySize_CPTAC3.png")

if (low_quality == 0) {
  message("All samples PASS library size QC ✅")
}

# ════════════════════════════════════════════════════════════════
# STEP 2: GENE FILTERING — Remove zero genes first
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 2: Gene Filtering ===")

zero_genes <- sum(rowSums(cptac_counts_raw) == 0)
message(paste("Genes with all zero counts:", zero_genes))

cptac_counts_nonzero <- cptac_counts_raw[rowSums(cptac_counts_raw) > 0, ]
message(paste("After zero removal:", nrow(cptac_counts_nonzero), "genes"))

# ── Custom 6-rule filtering (same logic as TCGA) ────────────────
message("\nApplying custom 6-rule filtering...")

# Align metadata to count matrix columns
cptac_meta <- cptac_meta[match(colnames(cptac_counts_nonzero), cptac_meta$barcode), ]
head(colnames(cptac_counts_nonzero), 10)  # counts ke sample names
head(cptac_meta$barcode, 10)    
normal_barcodes_c <- cptac_meta$barcode[cptac_meta$Condition == "Normal"]
tumor_barcodes_c  <- cptac_meta$barcode[cptac_meta$Condition == "Tumor"]

normal_counts_c <- cptac_counts_nonzero[, normal_barcodes_c, drop = FALSE]
tumor_counts_c  <- cptac_counts_nonzero[, tumor_barcodes_c,  drop = FALSE]

n_normal_c <- ncol(normal_counts_c)
n_tumor_c  <- ncol(tumor_counts_c)
message(paste("Normal samples:", n_normal_c, " | Tumor samples:", n_tumor_c))

normal_above10_c <- rowSums(normal_counts_c >= 10)
tumor_above10_c  <- rowSums(tumor_counts_c  >= 10)
normal_below10_c <- rowSums(normal_counts_c <  10)
tumor_below10_c  <- rowSums(tumor_counts_c  <  10)

normal_pct_above10_c <- normal_above10_c / n_normal_c * 100
tumor_pct_above10_c  <- tumor_above10_c  / n_tumor_c  * 100

both_expressed_c   <- normal_pct_above10_c >= 50 & tumor_pct_above10_c >= 50
normal_specific_c  <- normal_pct_above10_c >= 50 & tumor_pct_above10_c <  50
tumor_specific_c   <- normal_pct_above10_c <  50 & tumor_pct_above10_c >= 50
remove_gene_c      <- normal_pct_above10_c <  50 & tumor_pct_above10_c <  50

keep_custom_c <- both_expressed_c | normal_specific_c | tumor_specific_c

message(paste("Both Expressed :", sum(both_expressed_c)))
message(paste("Normal Specific:", sum(normal_specific_c)))
message(paste("Tumor Specific :", sum(tumor_specific_c)))
message(paste("Removed        :", sum(remove_gene_c)))

cptac_counts_filtered <- cptac_counts_nonzero[keep_custom_c, ]
message(paste("\nFinal genes kept:", nrow(cptac_counts_filtered)))
message(paste("Samples         :", ncol(cptac_counts_filtered)))

# ════════════════════════════════════════════════════════════════
# STEP 3: VST NORMALIZATION + PCA
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 3: VST Normalization + PCA ===")

cptac_counts_matrix <- as.matrix(cptac_counts_filtered)
mode(cptac_counts_matrix) <- "integer"
rownames(cptac_meta) <- cptac_meta$barcode

dds_qc_c <- DESeqDataSetFromMatrix(
  countData = cptac_counts_matrix,
  colData   = cptac_meta,
  design    = ~Condition
)

vst_data_c <- vst(dds_qc_c, blind = TRUE)
vst_matrix_c <- assay(vst_data_c)

pca_result_c <- prcomp(t(vst_matrix_c), scale. = FALSE)
pca_var_c <- pca_result_c$sdev^2
pca_var_pct_c <- round(pca_var_c / sum(pca_var_c) * 100, 1)

message(paste("PC1:", pca_var_pct_c[1], "% | PC2:", pca_var_pct_c[2], "%"))

pca_df_c <- data.frame(
  PC1 = pca_result_c$x[, 1],
  PC2 = pca_result_c$x[, 2],
  PC3 = pca_result_c$x[, 3],
  Condition = cptac_meta$Condition,
  Site      = cptac_meta$Primary_Site_Group,
  Barcode   = cptac_meta$barcode
)

p_pca_c <- ggplot(pca_df_c, aes(x = PC1, y = PC2, color = Condition)) +
  geom_point(size = 2.5, alpha = 0.8) +
  stat_ellipse(aes(group = Condition), level = 0.95, linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#2196F3", "Tumor" = "#F44336")) +
  labs(title = "PCA — CPTAC-3 (Custom Filtered Genes)",
       subtitle = paste0(nrow(cptac_counts_filtered), " genes"),
       x = paste0("PC1 (", pca_var_pct_c[1], "% variance)"),
       y = paste0("PC2 (", pca_var_pct_c[2], "% variance)")) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face="bold", hjust=0.5),
        plot.subtitle = element_text(hjust=0.5, color="gray40"))

ggsave("QC_PCA_CPTAC3.png", p_pca_c, width = 9, height = 7, dpi = 300, bg = "white")
message("Saved: QC_PCA_CPTAC3.png")

# ════════════════════════════════════════════════════════════════
# STEP 4: SAMPLE CORRELATION HEATMAP
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 4: Correlation Heatmap ===")

sample_cors_c <- cor(vst_matrix_c, method = "pearson")

annotation_col_c <- data.frame(
  Condition = cptac_meta$Condition,
  Site      = cptac_meta$Primary_Site_Group,
  row.names = colnames(vst_matrix_c)
)

ann_colors_c <- list(
  Condition = c("Normal" = "#2196F3", "Tumor" = "#F44336")
)

tryCatch({
  png("QC_Correlation_Heatmap_CPTAC3.png", width = 10, height = 9,
      units = "in", res = 300, bg = "white")
  pheatmap(sample_cors_c, annotation_col = annotation_col_c,
           annotation_colors = ann_colors_c,
           color = colorRampPalette(rev(brewer.pal(9, "RdYlBu")))(100),
           show_rownames = FALSE, show_colnames = FALSE,
           clustering_method = "ward.D2",
           main = "Sample Correlation — CPTAC-3")
  dev.off()
  message("Saved: QC_Correlation_Heatmap_CPTAC3.png")
}, error = function(e) { dev.off(); message(e$message) })

normal_cors_c <- sample_cors_c[normal_barcodes_c, normal_barcodes_c]
diag(normal_cors_c) <- NA
tumor_cors_c <- sample_cors_c[tumor_barcodes_c, tumor_barcodes_c]
diag(tumor_cors_c) <- NA

message(paste("Normal-Normal cor:", round(mean(normal_cors_c, na.rm=TRUE), 4)))
message(paste("Tumor-Tumor cor  :", round(mean(tumor_cors_c, na.rm=TRUE), 4)))

# ════════════════════════════════════════════════════════════════
# STEP 5: OUTLIER DETECTION
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 5: Outlier Detection ===")

mean_sample_cors_c <- rowMeans(sample_cors_c)
low_cor_samples_c <- names(mean_sample_cors_c[mean_sample_cors_c < 0.85])
message(paste("Samples with mean correlation < 0.85:", length(low_cor_samples_c)))
if (length(low_cor_samples_c) > 0) print(low_cor_samples_c)

find_outliers_c <- function(values, names, threshold = 3) {
  mean_val <- mean(values); sd_val <- sd(values)
  names[abs(values - mean_val) > threshold * sd_val]
}

normal_outliers_c <- find_outliers_c(
  pca_df_c$PC1[pca_df_c$Condition == "Normal"],
  pca_df_c$Barcode[pca_df_c$Condition == "Normal"]
)
tumor_outliers_c <- find_outliers_c(
  pca_df_c$PC1[pca_df_c$Condition == "Tumor"],
  pca_df_c$Barcode[pca_df_c$Condition == "Tumor"]
)
message(paste("Normal outliers:", length(normal_outliers_c)))
message(paste("Tumor outliers :", length(tumor_outliers_c)))

# ════════════════════════════════════════════════════════════════
# STEP 6: SAVE FINAL QC'd RAW COUNT MATRIX + METADATA AS CSV
# ════════════════════════════════════════════════════════════════
message("\n=== STEP 6: Saving final QC'd raw count matrix ===")

output_dir_qc_c <- "C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix/CPTAC3_Filtered_Matrices_all_sites"
if (!dir.exists(output_dir_qc_c)) dir.create(output_dir_qc_c)

write.csv(cptac_counts_filtered,ī
          file.path(output_dir_qc_c, "CPTAC3_QC_Filtered_Raw_Counts.csv"),
          row.names = TRUE)

write.csv(cptac_meta,
          file.path(output_dir_qc_c, "CPTAC3_QC_Filtered_Metadata.csv"),
          row.names = FALSE)

message(paste("Saved final QC'd matrix:", nrow(cptac_counts_filtered),
              "genes x", ncol(cptac_counts_filtered), "samples"))
message("  -> CPTAC3_QC_Filtered_Raw_Counts.csv")
message("  -> CPTAC3_QC_Filtered_Metadata.csv")

message("\n=== QC PHASE COMPLETE FOR CPTAC-3 ===\n")

# ============================================================
# SPLIT CPTAC-3 QC-FILTERED DATA BY PRIMARY_SITE_GROUP
# Input folder: CPTAC3_Filtered_Matrices_all_sites
# Output: Separate count + metadata files for each site
# ============================================================

setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project")

library(tidyverse)

# Load QC-filtered data
message("=== Loading QC-filtered CPTAC-3 data ===")

counts_qc <- read.csv(
  "Raw_count_matrix/CPTAC3_Filtered_Matrices_all_sites/CPTAC3_QC_Filtered_ALL_SITES_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)

meta_qc <- read.csv(
  "Raw_count_matrix/CPTAC3_Filtered_Matrices_all_sites/CPTAC3_QC_Filtered_ALL_SITES_Metadata.csv",
  check.names = FALSE
)

message(paste("Loaded:", nrow(counts_qc), "genes x", ncol(counts_qc), "samples"))
message(paste("Metadata:", nrow(meta_qc), "rows"))

# Check if Primary_Site_Group column exists
if (!("Primary_Site_Group" %in% colnames(meta_qc))) {
  stop("Primary_Site_Group column not found in metadata!")
}

# Get unique sites
sites <- unique(na.omit(meta_qc$Primary_Site_Group))
message(paste("Found", length(sites), "unique sites:"))
print(sites)

# Create output directory
out_base_dir <- "Raw_count_matrix/CPTAC3_Filtered_Matrices_all_sites/"
if (!dir.exists(out_base_dir)) dir.create(out_base_dir, recursive = TRUE)

# Loop through each site
for (site in sites) {
  message(paste("\n--- Processing:", site, "---"))
  
  # Get samples for this site
  site_samples_idx <- which(meta_qc$Primary_Site_Group == site)
  site_barcodes <- meta_qc$barcode[site_samples_idx]
  
  message(paste("  Samples:", length(site_barcodes)))
  
  # Subset counts and metadata
  site_counts <- counts_qc[, site_barcodes, drop = FALSE]
  site_meta <- meta_qc[site_samples_idx, , drop = FALSE]
  
  # Verify alignment
  if (!all(colnames(site_counts) == site_meta$barcode)) {
    message(paste("  ⚠ WARNING: Barcode mismatch for", site))
  }
  
  # Create safe filename
  safe_site_name <- gsub("[^A-Za-z0-9_]+", "_", site)
  safe_site_name <- gsub("_+$|^_+", "", safe_site_name)
  
  # Save files
  counts_file <- file.path(out_base_dir, paste0("CPTAC3_", safe_site_name, "_Raw_Counts.csv"))
  meta_file <- file.path(out_base_dir, paste0("CPTAC3_", safe_site_name, "_Metadata.csv"))
  
  write.csv(site_counts, counts_file, row.names = TRUE)
  write.csv(site_meta, meta_file, row.names = FALSE)
  
  message(paste("  ✓ Saved:", nrow(site_counts), "genes x", ncol(site_counts), "samples"))
}

message("\n=== SPLITTING COMPLETE ===")
message(paste("Output folder:", out_base_dir))
message(paste("Total sites processed:", length(sites)))



# ══════════════════════════════════════════════════════════════════
# DESeq2 ANALYSIS — CPTAC-3
# ══════════════════════════════════════════════════════════════════
message("=== STARTING DESeq2 ANALYSIS — CPTAC-3 ===")

# ── STEP 1: Prepare DESeq2 object (re-use filtered counts) ──────
cptac_counts_matrix2 <- as.matrix(cptac_counts_filtered)
mode(cptac_counts_matrix2) <- "integer"

dds_cptac <- DESeqDataSetFromMatrix(
  countData = cptac_counts_matrix2,
  colData   = cptac_meta,
  design    = ~Condition
)

message(paste("DESeq2 object:", nrow(dds_cptac), "genes x", ncol(dds_cptac), "samples"))

# ── STEP 2: Set reference level ─────────────────────────────────
dds_cptac$Condition <- relevel(dds_cptac$Condition, ref = "Normal")
message(paste("Reference level: Normal | Levels:",
              paste(levels(dds_cptac$Condition), collapse=", ")))

# ── STEP 3: Pre-filtering ────────────────────────────────────────
keep_c <- rowSums(counts(dds_cptac)) >= 10
dds_cptac <- dds_cptac[keep_c, ]
message(paste("After pre-filter:", nrow(dds_cptac), "genes"))

# ── STEP 4: Run DESeq2 ────────────────────────────────────────────
message("\nRunning DESeq2...")
dds_cptac <- DESeq(dds_cptac)
message("DESeq2 complete!")

# ── STEP 5: Extract results ───────────────────────────────────────
res_cptac <- results(dds_cptac, contrast = c("Condition", "Tumor", "Normal"))
message("\nResults summary:")
summary(res_cptac)

# ── STEP 6: Shrink log fold changes ──────────────────────────────
library(ashr)
res_cptac_shrunk <- lfcShrink(
  dds_cptac, contrast = c("Condition", "Tumor", "Normal"), type = "ashr"
)

# ── STEP 7: Annotate with gene symbols (using TCGA gene_info map) ─
message("\nAnnotating with gene symbols...")

res_cptac_df <- as.data.frame(res_cptac_shrunk)
res_cptac_df$Gene <- rownames(res_cptac_df)
res_cptac_df <- res_cptac_df %>% dplyr::filter(!is.na(padj))

# Reuse gene_id_symbol_map built earlier from TCGA gene_info_tcga
res_cptac_df <- res_cptac_df %>%
  dplyr::left_join(gene_id_symbol_map, by = "Gene") %>%
  dplyr::mutate(Gene_Symbol = ifelse(is.na(Gene_Symbol), Gene, Gene_Symbol))

message(paste("Total genes tested:", nrow(res_cptac_df)))

# ── STEP 8: Filter significant genes ─────────────────────────────
sig_genes_cptac <- res_cptac_df %>%
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1) %>%
  dplyr::mutate(Direction = ifelse(log2FoldChange > 0,
                                   "Upregulated", "Downregulated"))

message(paste("Significant DEGs:", nrow(sig_genes_cptac)))
print(table(sig_genes_cptac$Direction))

res_cptac_df <- res_cptac_df %>%
  dplyr::mutate(
    Significance = dplyr::case_when(
      padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# ── STEP 9: Define circadian genes ───────────────────────────────
circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1", "CRY2", "NR1D1", "NR1D2",
                     "GAPDH", "RORA", "RORB", "RORC")

circadian_results_cptac <- res_cptac_df %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

message("\n=== CIRCADIAN GENES — CPTAC-3 RESULTS ===")
print(circadian_results_cptac[, c("Gene", "Gene_Symbol",
                                  "log2FoldChange", "pvalue", "padj",
                                  "Significance")])

# ── STEP 10: Volcano Plot with circadian gene labels ─────────────
message("\nGenerating Volcano Plot...")

volcano_colors <- c("Upregulated"     = "#F44336",
                    "Downregulated"  = "#2196F3",
                    "Not Significant"= "gray70")

top_genes_label_c <- res_cptac_df %>%
  dplyr::filter(Significance != "Not Significant") %>%
  dplyr::arrange(padj) %>% head(15)

circadian_label_df_c <- res_cptac_df %>%
  dplyr::filter(Gene_Symbol %in% circadian_genes)

p_volcano_cptac <- ggplot(res_cptac_df,
                          aes(x = log2FoldChange, y = -log10(padj),
                              color = Significance)) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  scale_color_manual(values = volcano_colors) +
  ggrepel::geom_text_repel(
    data = top_genes_label_c, aes(label = Gene_Symbol),
    size = 3, color = "gray30", max.overlaps = 20, segment.color = "gray50"
  ) +
  geom_point(data = circadian_label_df_c,
             aes(x = log2FoldChange, y = -log10(padj)),
             color = "black", size = 3, shape = 21, fill = "yellow", stroke = 1) +
  ggrepel::geom_text_repel(
    data = circadian_label_df_c, aes(label = Gene_Symbol),
    size = 4, fontface = "bold", color = "black",
    box.padding = 0.5, max.overlaps = 20,
    segment.color = "black", min.segment.length = 0
  ) +
  labs(title = "Volcano Plot — CPTAC-3 (Tumor vs Normal)",
       subtitle = paste0("Significant genes: ", nrow(sig_genes_cptac),
                         " | Circadian genes highlighted (yellow)"),
       x = "log2 Fold Change", y = "-log10(adjusted p-value)", color = "Status") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(size=14, face="bold", hjust=0.5),
        plot.subtitle = element_text(size=11, hjust=0.5, color="gray40"))

ggsave("DESeq2_VolcanoPlot_CPTAC3_WithSymbols.png", plot = p_volcano_cptac,
       width = 12, height = 9, dpi = 300, bg = "white")
message("Saved: DESeq2_VolcanoPlot_CPTAC3_WithSymbols.png")

# ── STEP 11: MA Plot with circadian gene labels ──────────────────
message("Generating MA Plot...")

ma_df_c <- res_cptac_df %>%
  dplyr::filter(!is.na(baseMean) & baseMean > 0) %>%
  dplyr::mutate(Significant = ifelse(padj < 0.1, "Significant", "Not Significant"))

ma_circadian_df_c <- ma_df_c %>% dplyr::filter(Gene_Symbol %in% circadian_genes)

p_ma_cptac <- ggplot(ma_df_c, aes(x = baseMean, y = log2FoldChange, color = Significant)) +
  geom_point(alpha = 0.4, size = 1) +
  scale_x_log10() +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  scale_color_manual(values = c("Significant" = "#2196F3", "Not Significant" = "gray60")) +
  geom_point(data = ma_circadian_df_c, aes(x = baseMean, y = log2FoldChange),
             color = "black", size = 3, shape = 21, fill = "yellow", stroke = 1) +
  ggrepel::geom_text_repel(
    data = ma_circadian_df_c, aes(label = Gene_Symbol),
    size = 4, fontface = "bold", color = "black",
    box.padding = 0.5, max.overlaps = 20,
    segment.color = "black", min.segment.length = 0
  ) +
  labs(title = "MA Plot — CPTAC-3 (Tumor vs Normal)",
       subtitle = "Circadian genes highlighted (yellow)",
       x = "Mean of Normalized Counts (log scale)", y = "log2 Fold Change",
       color = "Status") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(size=14, face="bold", hjust=0.5),
        plot.subtitle = element_text(size=11, hjust=0.5, color="gray40"))

ggsave("DESeq2_MAplot_CPTAC3_WithSymbols.png", plot = p_ma_cptac,
       width = 11, height = 8, dpi = 300, bg = "white")
message("Saved: DESeq2_MAplot_CPTAC3_WithSymbols.png")

# ── STEP 12: Save all DESeq2 results ─────────────────────────────
output_dir_deseq_cptac <- "DESeq2_Results_CPTAC3"
if (!dir.exists(output_dir_deseq_cptac)) dir.create(output_dir_deseq_cptac)

write.csv(res_cptac_df,
          file.path(output_dir_deseq_cptac, "CPTAC3_All_Genes_WithSymbols.csv"),
          row.names = FALSE)
write.csv(sig_genes_cptac,
          file.path(output_dir_deseq_cptac, "CPTAC3_Significant_DEGs_WithSymbols.csv"),
          row.names = FALSE)
write.csv(circadian_results_cptac,
          file.path(output_dir_deseq_cptac, "Circadian_Genes_Results_CPTAC3.csv"),
          row.names = FALSE)

up_genes_cptac <- sig_genes_cptac %>% dplyr::filter(Direction == "Upregulated")
down_genes_cptac <- sig_genes_cptac %>% dplyr::filter(Direction == "Downregulated")

write.csv(up_genes_cptac,
          file.path(output_dir_deseq_cptac, "CPTAC3_Upregulated_Genes.csv"),
          row.names = FALSE)
write.csv(down_genes_cptac,
          file.path(output_dir_deseq_cptac, "CPTAC3_Downregulated_Genes.csv"),
          row.names = FALSE)

norm_counts_cptac <- counts(dds_cptac, normalized = TRUE)
write.csv(norm_counts_cptac,
          file.path(output_dir_deseq_cptac, "CPTAC3_Normalized_Counts.csv"),
          row.names = TRUE)

message("\n=== ALL FILES SAVED (CPTAC-3) ===")
message(paste("QC folder    :", output_dir_qc_c))
message(paste("DESeq2 folder:", output_dir_deseq_cptac))

# ── FINAL SUMMARY ─────────────────────────────────────────────────
message("\n=== FINAL SUMMARY — CPTAC-3 ===")
message(paste("QC'd genes (custom filter):", nrow(cptac_counts_filtered)))
message(paste("Total genes tested (DESeq2):", nrow(res_cptac_df)))
message(paste("Significant DEGs           :", nrow(sig_genes_cptac)))
message(paste("Upregulated in Tumor       :", nrow(up_genes_cptac)))
message(paste("Downregulated in Tumor     :", nrow(down_genes_cptac)))











library(DESeq2)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(ashr)

setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")

# ════════════════════════════════════════════════════════════════
# CONFIG
# ════════════════════════════════════════════════════════════════
site_dir <- "CPTAC3_Filtered_Matrices_all_sites/by_site"

site_info <- list(
  list(name = "Cheek_Mucosa",          file_prefix = "CPTAC3_Cheek_Mucosa"),
  list(name = "Floor_of_Mouth",        file_prefix = "CPTAC3_Floor_of_Mouth"),
  list(name = "Gum",                   file_prefix = "CPTAC3_Gum"),
  list(name = "Lip",                   file_prefix = "CPTAC3_Lip"),
  list(name = "Other_and_Ill_Defined", file_prefix = "CPTAC3_Other_and_ill_defined"),
  list(name = "Tongue",                file_prefix = "CPTAC3_Tongue")
)

# ── Gene symbol mapping ─────────────────────────────────────────
if (!exists("gene_id_symbol_map")) {
  if (file.exists("Gene_ID_to_Symbol_Mapping.csv")) {
    gene_id_symbol_map <- read.csv("Gene_ID_to_Symbol_Mapping.csv")
    message("Loaded gene_id_symbol_map from saved CSV.")
  } else {
    stop("gene_id_symbol_map not found! Load TCGA session or CSV first.")
  }
}

# ── Highlight genes — Circadian + ACTB ─────────────────────────
circadian_genes <- c("CLOCK", "BMAL1", "PER1", "PER2", "PER3",
                     "CRY1",  "CRY2",  "NR1D1","NR1D2",
                     "GAPDH", "RORA",  "RORB", "RORC",
                     "ACTB")   # ← ACTB added here

volcano_colors <- c("Upregulated"     = "#F44336",
                    "Downregulated"   = "#2196F3",
                    "Not Significant" = "gray70")

# ════════════════════════════════════════════════════════════════
# MASTER LOOP
# ════════════════════════════════════════════════════════════════
all_sites_summary <- list()

for (site in site_info) {
  
  site_name   <- site$name
  file_prefix <- site$file_prefix
  
  message("\n", strrep("═", 60))
  message(paste("▶  Processing site:", site_name))
  message(strrep("═", 60))
  
  # ── Paths ──────────────────────────────────────────────────────
  counts_path <- file.path(site_dir, paste0(file_prefix, "_Raw_Counts.csv"))
  meta_path   <- file.path(site_dir, paste0(file_prefix, "_Metadata.csv"))
  
  if (!file.exists(counts_path) || !file.exists(meta_path)) {
    warning(paste("Files not found for site:", site_name, "— SKIPPING"))
    next
  }
  
  # ── Output folder ──────────────────────────────────────────────
  out_dir <- paste0("DESeq2_Results_", site_name)
  if (!dir.exists(out_dir)) dir.create(out_dir)
  
  # ════════════════════════════════════════════════════════════════
  # STEP 1: LOAD DATA
  # ════════════════════════════════════════════════════════════════
  counts_raw <- read.csv(counts_path, row.names = 1, check.names = FALSE)
  meta_df    <- read.csv(meta_path,   check.names = FALSE)
  
  message(paste("Loaded:", nrow(counts_raw), "genes x",
                ncol(counts_raw), "samples |",
                "Metadata rows:", nrow(meta_df)))
  print(table(meta_df$Condition))
  
  if (length(unique(meta_df$Condition)) < 2) {
    warning(paste("Only 1 condition found for", site_name, "— SKIPPING"))
    next
  }
  
  # ── Align columns ──────────────────────────────────────────────
  counts_raw        <- counts_raw[, meta_df$barcode]
  stopifnot(all(colnames(counts_raw) == meta_df$barcode))
  counts_mat        <- as.matrix(counts_raw)
  mode(counts_mat)  <- "integer"
  rownames(meta_df) <- meta_df$barcode
  
  # ════════════════════════════════════════════════════════════════
  # STEP 2-3: DESeq2
  # ════════════════════════════════════════════════════════════════
  dds <- DESeqDataSetFromMatrix(
    countData = counts_mat,
    colData   = meta_df,
    design    = ~Condition
  )
  
  dds$Condition <- relevel(dds$Condition, ref = "Normal")
  
  keep <- rowSums(counts(dds)) >= 10
  dds  <- dds[keep, ]
  message(paste("After pre-filter:", nrow(dds), "genes"))
  
  dds <- DESeq(dds)
  message("DESeq2 complete!")
  
  # ════════════════════════════════════════════════════════════════
  # STEP 4: RESULTS + LFC SHRINKAGE
  # ════════════════════════════════════════════════════════════════
  res        <- results(dds, contrast = c("Condition", "Tumor", "Normal"))
  res_shrunk <- lfcShrink(dds,
                          contrast = c("Condition", "Tumor", "Normal"),
                          type     = "ashr")
  
  # ════════════════════════════════════════════════════════════════
  # STEP 5: ANNOTATE
  # ════════════════════════════════════════════════════════════════
  res_df <- as.data.frame(res_shrunk)
  res_df$Gene <- rownames(res_df)
  res_df <- res_df %>%
    dplyr::filter(!is.na(padj)) %>%
    dplyr::left_join(gene_id_symbol_map, by = "Gene") %>%
    dplyr::mutate(Gene_Symbol = ifelse(is.na(Gene_Symbol), Gene, Gene_Symbol))
  
  # ════════════════════════════════════════════════════════════════
  # STEP 6: CLASSIFY SIGNIFICANCE
  # ════════════════════════════════════════════════════════════════
  res_df <- res_df %>%
    dplyr::mutate(
      Significance = dplyr::case_when(
        padj < 0.05 & log2FoldChange >  1 ~ "Upregulated",
        padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
        TRUE ~ "Not Significant"
      )
    )
  
  sig_genes  <- res_df %>%
    dplyr::filter(Significance != "Not Significant") %>%
    dplyr::mutate(Direction = Significance)
  
  up_genes   <- sig_genes %>% dplyr::filter(Direction == "Upregulated")
  down_genes <- sig_genes %>% dplyr::filter(Direction == "Downregulated")
  
  message(paste("Significant DEGs:", nrow(sig_genes),
                "| Up:", nrow(up_genes),
                "| Down:", nrow(down_genes)))
  
  # ════════════════════════════════════════════════════════════════
  # STEP 7: HIGHLIGHT GENES (Circadian + ACTB)
  # ════════════════════════════════════════════════════════════════
  highlight_res <- res_df %>%
    dplyr::filter(Gene_Symbol %in% circadian_genes) %>%
    dplyr::mutate(
      Gene_Type = ifelse(Gene_Symbol == "ACTB",
                         "ACTB", "Circadian")
    )
  
  circadian_res <- highlight_res   # for CSV saving (all highlighted genes)
  
  message("Highlighted genes found:")
  print(highlight_res[, c("Gene_Symbol", "log2FoldChange",
                          "padj", "Significance", "Gene_Type")])
  
  # ════════════════════════════════════════════════════════════════
  # STEP 8: VOLCANO PLOT
  # ════════════════════════════════════════════════════════════════
  top_labels <- res_df %>%
    dplyr::filter(Significance != "Not Significant") %>%
    dplyr::arrange(padj) %>%
    head(15)
  
  # Separate data for different highlight colors
  circ_only <- highlight_res %>% dplyr::filter(Gene_Type == "Circadian")
  actb_only <- highlight_res %>% dplyr::filter(Gene_Type == "ACTB")
  
  p_volcano <- ggplot(res_df,
                      aes(x = log2FoldChange,
                          y = -log10(padj),
                          color = Significance)) +
    geom_point(alpha = 0.5, size = 1.0) +
    geom_vline(xintercept = c(-1, 1),
               linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", color = "black") +
    scale_color_manual(values = volcano_colors) +
    
    # Top significant genes — gray labels
    ggrepel::geom_text_repel(
      data = top_labels,
      aes(label = Gene_Symbol),
      size = 3, color = "gray30",
      max.overlaps = 20,
      segment.color = "gray50"
    ) +
    
    # Circadian genes — YELLOW highlight
    geom_point(data = circ_only,
               aes(x = log2FoldChange, y = -log10(padj)),
               color = "black", size = 3.5, shape = 21,
               fill = "yellow", stroke = 1.2,
               inherit.aes = FALSE) +
    ggrepel::geom_text_repel(
      data = circ_only,
      aes(x = log2FoldChange, y = -log10(padj), label = Gene_Symbol),
      size = 4, fontface = "bold", color = "darkgoldenrod4",
      box.padding = 0.5, max.overlaps = 20,
      segment.color = "darkgoldenrod4", min.segment.length = 0,
      inherit.aes = FALSE
    ) +
    
    # ACTB — ORANGE highlight (distinct from circadian)
    geom_point(data = actb_only,
               aes(x = log2FoldChange, y = -log10(padj)),
               color = "black", size = 4.5, shape = 21,
               fill = "#FF6B00", stroke = 1.5,
               inherit.aes = FALSE) +
    ggrepel::geom_text_repel(
      data = actb_only,
      aes(x = log2FoldChange, y = -log10(padj), label = Gene_Symbol),
      size = 4.5, fontface = "bold.italic", color = "#FF6B00",
      box.padding = 0.6, max.overlaps = 20,
      segment.color = "#FF6B00", min.segment.length = 0,
      inherit.aes = FALSE
    ) +
    
    # Legend annotation for highlight colors
    annotate("point", x = Inf, y = Inf,
             shape = 21, size = 3, fill = "yellow",
             color = "black", stroke = 1) +
    annotate("point", x = Inf, y = Inf,
             shape = 21, size = 3, fill = "#FF6B00",
             color = "black", stroke = 1) +
    
    labs(
      title    = paste0("Volcano Plot — ",
                        gsub("_", " ", site_name),
                        " (Tumor vs Normal)"),
      subtitle = paste0("DEGs: ", nrow(sig_genes),
                        "  |  ",
                        "\u25CF Yellow = Circadian genes",
                        "  |  ",
                        "\u25CF Orange = ACTB"),
      x     = "log2 Fold Change",
      y     = "-log10(adjusted p-value)",
      color = "Status"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(size = 14, face = "bold",  hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray40")
    )
  
  ggsave(file.path(out_dir, paste0(site_name, "_VolcanoPlot.png")),
         plot = p_volcano, width = 12, height = 9,
         dpi = 300, bg = "white")
  message(paste("Saved: Volcano plot →", out_dir))
  
  # ════════════════════════════════════════════════════════════════
  # STEP 9: MA PLOT
  # ════════════════════════════════════════════════════════════════
  ma_df <- res_df %>%
    dplyr::filter(!is.na(baseMean) & baseMean > 0) %>%
    dplyr::mutate(Significant = ifelse(padj < 0.1,
                                       "Significant", "Not Significant"))
  
  ma_highlight <- ma_df %>%
    dplyr::filter(Gene_Symbol %in% circadian_genes) %>%
    dplyr::mutate(Gene_Type = ifelse(Gene_Symbol == "ACTB",
                                     "ACTB", "Circadian"))
  
  ma_circ_only <- ma_highlight %>% dplyr::filter(Gene_Type == "Circadian")
  ma_actb_only <- ma_highlight %>% dplyr::filter(Gene_Type == "ACTB")
  
  p_ma <- ggplot(ma_df,
                 aes(x = baseMean, y = log2FoldChange,
                     color = Significant)) +
    geom_point(alpha = 0.4, size = 1) +
    scale_x_log10() +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
    scale_color_manual(values = c("Significant"     = "#2196F3",
                                  "Not Significant" = "gray60")) +
    
    # Circadian — YELLOW
    geom_point(data = ma_circ_only,
               aes(x = baseMean, y = log2FoldChange),
               color = "black", size = 3.5, shape = 21,
               fill = "yellow", stroke = 1.2,
               inherit.aes = FALSE) +
    ggrepel::geom_text_repel(
      data = ma_circ_only,
      aes(x = baseMean, y = log2FoldChange, label = Gene_Symbol),
      size = 4, fontface = "bold", color = "darkgoldenrod4",
      box.padding = 0.5, max.overlaps = 20,
      segment.color = "darkgoldenrod4", min.segment.length = 0,
      inherit.aes = FALSE
    ) +
    
    # ACTB — ORANGE
    geom_point(data = ma_actb_only,
               aes(x = baseMean, y = log2FoldChange),
               color = "black", size = 4.5, shape = 21,
               fill = "#FF6B00", stroke = 1.5,
               inherit.aes = FALSE) +
    ggrepel::geom_text_repel(
      data = ma_actb_only,
      aes(x = baseMean, y = log2FoldChange, label = Gene_Symbol),
      size = 4.5, fontface = "bold.italic", color = "#FF6B00",
      box.padding = 0.6, max.overlaps = 20,
      segment.color = "#FF6B00", min.segment.length = 0,
      inherit.aes = FALSE
    ) +
    
    labs(
      title    = paste0("MA Plot — ",
                        gsub("_", " ", site_name),
                        " (Tumor vs Normal)"),
      subtitle = paste0("\u25CF Yellow = Circadian genes",
                        "  |  \u25CF Orange = ACTB"),
      x     = "Mean of Normalized Counts (log scale)",
      y     = "log2 Fold Change",
      color = "Status"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(size = 14, face = "bold",  hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray40")
    )
  
  ggsave(file.path(out_dir, paste0(site_name, "_MAplot.png")),
         plot = p_ma, width = 11, height = 8,
         dpi = 300, bg = "white")
  message(paste("Saved: MA plot →", out_dir))
  
  # ════════════════════════════════════════════════════════════════
  # STEP 10: SAVE CSVs
  # ════════════════════════════════════════════════════════════════
  write.csv(res_df,
            file.path(out_dir, paste0(site_name, "_All_Genes.csv")),
            row.names = FALSE)
  write.csv(sig_genes,
            file.path(out_dir, paste0(site_name, "_Significant_DEGs.csv")),
            row.names = FALSE)
  write.csv(up_genes,
            file.path(out_dir, paste0(site_name, "_Upregulated_Genes.csv")),
            row.names = FALSE)
  write.csv(down_genes,
            file.path(out_dir, paste0(site_name, "_Downregulated_Genes.csv")),
            row.names = FALSE)
  write.csv(circadian_res,
            file.path(out_dir, paste0(site_name, "_Circadian_and_ACTB_Genes.csv")),
            row.names = FALSE)
  
  norm_counts <- counts(dds, normalized = TRUE)
  write.csv(norm_counts,
            file.path(out_dir, paste0(site_name, "_Normalized_Counts.csv")),
            row.names = TRUE)
  
  message(paste("✔  All files saved to:", out_dir))
  
  # ── Collect summary ────────────────────────────────────────────
  all_sites_summary[[site_name]] <- data.frame(
    Site            = site_name,
    Genes_Tested    = nrow(res_df),
    Significant     = nrow(sig_genes),
    Upregulated     = nrow(up_genes),
    Downregulated   = nrow(down_genes),
    Circadian_Found = nrow(circ_only),
    ACTB_Found      = nrow(actb_only)
  )
  
} # ── END LOOP ──

# ════════════════════════════════════════════════════════════════
# MASTER SUMMARY TABLE
# ════════════════════════════════════════════════════════════════
summary_table <- dplyr::bind_rows(all_sites_summary)
message("\n", strrep("═", 60))
message("MASTER SUMMARY — ALL SITES")
message(strrep("═", 60))
print(summary_table)

write.csv(summary_table,
          "DESeq2_AllSites_SummaryTable.csv",
          row.names = FALSE)
message("Saved: DESeq2_AllSites_SummaryTable.csv")