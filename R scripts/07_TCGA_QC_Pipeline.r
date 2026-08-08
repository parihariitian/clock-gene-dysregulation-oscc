# ── Load required libraries ────────────────────────────────────
library(DESeq2)
library(ggplot2)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)

# ── Set working directory ─────────────────────────────────────
setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")

message("Working directory set:")
print(getwd())

# ── Load TCGA HNSC data first ─────────────────────────────────
message("\nLoading TCGA HNSC data...")

# Load count matrix
tcga_counts <- read.csv(
  "OSCC_Primary_Site5_Matrices/ALL_SITES_Raw_Counts.csv",
  row.names = 1,
  check.names = FALSE
)

# Load metadata
tcga_metadata <- read.csv(
  "OSCC_Primary_Site5_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)

message(paste("Count matrix:", nrow(tcga_counts),
              "genes x", ncol(tcga_counts), "samples"))
message(paste("Metadata rows:", nrow(tcga_metadata)))

# ── Check data ────────────────────────────────────────────────
message("\nFirst 5 rows, first 3 columns of counts:")
print(tcga_counts[1:5, 1:3])

message("\nMetadata columns:")
print(colnames(tcga_metadata))

message("\nCondition breakdown:")
print(table(tcga_metadata$Condition, useNA = "ifany"))

message("\nSite breakdown:")
print(table(tcga_metadata$Primary_Site_Group,
            tcga_metadata$Condition,
            useNA = "ifany"))


# ── Fix duplicate row names while reading ─────────────────────
message("Loading TCGA HNSC count matrix...")

# Read without row.names first
tcga_counts_raw <- read.csv(
  "OSCC_Primary_Site5_Matrices/ALL_SITES_Raw_Counts.csv",
  check.names = FALSE
)

# Check first column name
message("First column name:")
print(colnames(tcga_counts_raw)[1])

# Check first few values of first column
message("\nFirst 10 values of first column:")
print(tcga_counts_raw[1:10, 1])

# Check for duplicates in first column
message("\nDuplicate gene IDs:")
dup_genes <- sum(duplicated(tcga_counts_raw[, 1]))
message(paste("Total duplicates:", dup_genes))

# Check which genes are duplicated
if (dup_genes > 0) {
  message("\nDuplicated gene names:")
  print(tcga_counts_raw[duplicated(tcga_counts_raw[, 1]), 1])
}

# ── Check duplicate genes and their count values ──────────────
message("Checking duplicate gene values...")

# List of duplicate gene IDs
dup_gene_ids <- c(
  "ENSG00000002586", "ENSG00000124333", "ENSG00000124334",
  "ENSG00000167393", "ENSG00000169084", "ENSG00000169093",
  "ENSG00000169100", "ENSG00000178605", "ENSG00000182162",
  "ENSG00000182378", "ENSG00000182484", "ENSG00000185291",
  "ENSG00000185960", "ENSG00000196433", "ENSG00000197976",
  "ENSG00000198223", "ENSG00000205755", "ENSG00000214717"
)

# Check each duplicate gene
for (gene in dup_gene_ids) {
  
  # Find all rows with this gene ID
  gene_rows <- tcga_counts_raw[
    tcga_counts_raw[, 1] == gene, ]
  
  message(paste("\nGene:", gene))
  message(paste("Number of rows:", nrow(gene_rows)))
  
  # Show row sums for each occurrence
  # (total counts across all samples)
  count_cols <- gene_rows[, -1]  # Remove gene ID column
  row_totals <- rowSums(count_cols)
  message("Row totals (sum across all samples):")
  print(row_totals)
}


# ── Fix duplicate genes — keep row with higher counts ──────────
message("Fixing duplicate gene IDs...")
message(paste("Before fix:", nrow(tcga_counts_raw), "rows"))

# Keep only first occurrence of each gene ID
# (first row always has actual counts, second is all zeros)
tcga_counts_raw <- tcga_counts_raw[
  !duplicated(tcga_counts_raw[, 1]), ]

message(paste("After fix:", nrow(tcga_counts_raw), "rows"))
message(paste("Removed:", 18, "duplicate zero rows"))

# ── Set gene IDs as row names ──────────────────────────────────
rownames(tcga_counts_raw) <- tcga_counts_raw[, 1]
tcga_counts <- tcga_counts_raw[, -1]  # Remove gene ID column

# Verify no more duplicates
message(paste("Duplicate check after fix:",
              sum(duplicated(rownames(tcga_counts)))))

message(paste("\nFinal count matrix:",
              nrow(tcga_counts), "genes x",
              ncol(tcga_counts), "samples"))

# ── Load metadata ──────────────────────────────────────────────
message("\nLoading metadata...")
tcga_metadata <- read.csv(
  "OSCC_Primary_Site5_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)

message(paste("Metadata rows:", nrow(tcga_metadata)))

# ── Validate barcode match ─────────────────────────────────────
message("\nValidating barcodes match...")
message(paste("Count matrix samples:",
              ncol(tcga_counts)))
message(paste("Metadata samples:",
              nrow(tcga_metadata)))

# Check if barcodes match
barcodes_match <- all(colnames(tcga_counts) %in%
                        tcga_metadata$barcode)
message(paste("All barcodes match:", barcodes_match))

# Reorder metadata to match count matrix
tcga_metadata <- tcga_metadata[
  match(colnames(tcga_counts),
        tcga_metadata$barcode), ]

message(paste("Validation:",
              all(colnames(tcga_counts) ==
                    tcga_metadata$barcode)))

# ── Final check ───────────────────────────────────────────────
message("\nCondition breakdown:")
print(table(tcga_metadata$Condition, useNA = "ifany"))

message("\nSite breakdown:")
print(table(tcga_metadata$Primary_Site_Group,
            tcga_metadata$Condition,
            useNA = "ifany"))

message("\n=== DATA LOADED SUCCESSFULLY ===")
message("Ready for QC Step 1.1 — Library Size Check!")



# ══════════════════════════════════════════════════════════════
# STEP 1.1 — LIBRARY SIZE CHECK
# ══════════════════════════════════════════════════════════════

# ── Calculate library size for each sample ────────────────────
message("Calculating library sizes...")

library_sizes <- colSums(tcga_counts)

message(paste("Total samples:", length(library_sizes)))
message(paste("Min library size:", 
              format(min(library_sizes), big.mark = ",")))
message(paste("Max library size:", 
              format(max(library_sizes), big.mark = ",")))
message(paste("Mean library size:", 
              format(round(mean(library_sizes)), big.mark = ",")))
message(paste("Median library size:", 
              format(round(median(library_sizes)), big.mark = ",")))

# ── Check how many samples below threshold ────────────────────
threshold <- 1000000  # 1 million reads minimum

low_quality <- sum(library_sizes < threshold)
message(paste("\nSamples below 1M reads:", low_quality))

if (low_quality > 0) {
  message("Low quality samples:")
  print(library_sizes[library_sizes < threshold])
}

# ── Add metadata info to library sizes ────────────────────────
lib_size_df <- data.frame(
  Sample    = names(library_sizes),
  LibSize   = library_sizes,
  Condition = tcga_metadata$Condition,
  Site      = tcga_metadata$Primary_Site_Group
)

# ── Plot 1 — Library size barplot colored by Condition ────────
p1 <- ggplot(lib_size_df,
             aes(x    = reorder(Sample, LibSize),
                 y    = LibSize / 1e6,
                 fill = Condition)) +
  geom_bar(stat  = "identity",
           width = 1) +
  geom_hline(yintercept = 1,
             color      = "red",
             linetype   = "dashed",
             linewidth  = 0.8) +
  annotate("text",
           x     = 10,
           y     = 1.5,
           label = "Minimum threshold (1M)",
           color = "red",
           size  = 3.5) +
  scale_fill_manual(values = c("Normal" = "#2196F3",
                               "Tumor"  = "#F44336")) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title    = "Library Size Per Sample — TCGA HNSC",
    subtitle = "Red line = minimum threshold (1 Million reads)",
    x        = "Samples (ordered by library size)",
    y        = "Library Size (Millions)",
    fill     = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    axis.text.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

# ── Plot 2 — Library size boxplot by Condition ────────────────
p2 <- ggplot(lib_size_df,
             aes(x    = Condition,
                 y    = LibSize / 1e6,
                 fill = Condition)) +
  geom_boxplot(alpha   = 0.7,
               outlier.color = "black",
               outlier.size  = 2) +
  geom_jitter(aes(color = Condition),
              width = 0.2,
              size  = 1.5,
              alpha = 0.5) +
  geom_hline(yintercept = 1,
             color      = "red",
             linetype   = "dashed",
             linewidth  = 0.8) +
  scale_fill_manual(values  = c("Normal" = "#2196F3",
                                "Tumor"  = "#F44336")) +
  scale_color_manual(values = c("Normal" = "#1565C0",
                                "Tumor"  = "#B71C1C")) +
  labs(
    title = "Library Size Distribution by Condition",
    x     = "Condition",
    y     = "Library Size (Millions)",
    fill  = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )

# ── Plot 3 — Library size boxplot by Site ─────────────────────
p3 <- ggplot(lib_size_df,
             aes(x    = reorder(Site, LibSize, median),
                 y    = LibSize / 1e6,
                 fill = Site)) +
  geom_boxplot(alpha   = 0.7,
               outlier.color = "black",
               outlier.size  = 2) +
  geom_hline(yintercept = 1,
             color      = "red",
             linetype   = "dashed",
             linewidth  = 0.8) +
  labs(
    title = "Library Size Distribution by Site",
    x     = "Primary Site",
    y     = "Library Size (Millions)",
    fill  = "Site"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    axis.text.x     = element_text(angle = 30,
                                   hjust = 1,
                                   size  = 10),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )

# ── Combine plots ─────────────────────────────────────────────
library(gridExtra)

combined_plot <- grid.arrange(
  p1, p2, p3,
  ncol = 2,
  nrow = 2,
  top  = grid::textGrob(
    "TCGA HNSC — Library Size QC",
    gp = grid::gpar(fontsize = 16,
                    fontface = "bold")
  )
)

# ── Save plot ─────────────────────────────────────────────────
ggsave(
  "QC_Library_Size_TCGA.png",
  plot   = combined_plot,
  width  = 16,
  height = 12,
  dpi    = 300,
  bg     = "white"
)

message("Plot saved: QC_Library_Size_TCGA.png")

# ── Summary ───────────────────────────────────────────────────
message("\n=== LIBRARY SIZE QC SUMMARY ===")
message(paste("Total samples     :", length(library_sizes)))
message(paste("Min library size  :",
              format(min(library_sizes), big.mark = ",")))
message(paste("Max library size  :",
              format(max(library_sizes), big.mark = ",")))
message(paste("Mean library size :",
              format(round(mean(library_sizes)), big.mark = ",")))
message(paste("Below threshold   :", low_quality, "samples"))

if (low_quality == 0) {
  message("All samples PASS library size QC ✅")
  message("Ready for Step 1.2 — Gene Filtering!")
} else {
  message(paste("WARNING:", low_quality,
                "samples need to be removed!"))
}




# ══════════════════════════════════════════════════════════════
# STEP 1.2 — GENE FILTERING
# ══════════════════════════════════════════════════════════════

library(edgeR)

# ── Check before filtering ────────────────────────────────────
message("=== GENE FILTERING ===")
message(paste("Before filtering:",
              nrow(tcga_counts), "genes x",
              ncol(tcga_counts), "samples"))

# ── Check zero genes ──────────────────────────────────────────
zero_genes <- sum(rowSums(tcga_counts) == 0)
message(paste("Genes with all zero counts:", zero_genes))

# ── Method 1 — Basic filtering ────────────────────────────────
# Keep genes with at least 10 counts in at least 10 samples
keep_basic <- rowSums(tcga_counts >= 10) >= 10
message(paste("\nMethod 1 (basic) — genes kept:",
              sum(keep_basic)))

# ── Method 2 — CPM based filtering (recommended) ──────────────
# Keep genes with CPM > 1 in at least
# minimum group size samples
min_group_size <- min(table(tcga_metadata$Condition))
message(paste("\nMinimum group size:", min_group_size))

# Calculate CPM
cpm_matrix <- cpm(tcga_counts)

# Keep genes with CPM > 1 in at least min_group_size samples
keep_cpm <- rowSums(cpm_matrix > 1) >= min_group_size
message(paste("Method 2 (CPM>1) — genes kept:",
              sum(keep_cpm)))

# ── Method 3 — filterByExpr (DESeq2 recommended) ──────────────
keep_expr <- filterByExpr(
  tcga_counts,
  group = tcga_metadata$Condition
)
message(paste("Method 3 (filterByExpr) — genes kept:",
              sum(keep_expr)))

# ── Compare methods ───────────────────────────────────────────
message("\n=== METHOD COMPARISON ===")
comparison <- data.frame(
  Method   = c("Original",
               "Basic (>=10 counts in >=10 samples)",
               "CPM > 1 in min group size",
               "filterByExpr"),
  Genes    = c(nrow(tcga_counts),
               sum(keep_basic),
               sum(keep_cpm),
               sum(keep_expr)),
  Removed  = c(0,
               nrow(tcga_counts) - sum(keep_basic),
               nrow(tcga_counts) - sum(keep_cpm),
               nrow(tcga_counts) - sum(keep_expr))
)
print(comparison)

# ── Apply filterByExpr (recommended) ─────────────────────────
message("\nApplying filterByExpr method...")
tcga_counts_filtered <- tcga_counts[keep_expr, ]

message(paste("After filtering:",
              nrow(tcga_counts_filtered), "genes x",
              ncol(tcga_counts_filtered), "samples"))

# ── Plot gene filtering results ───────────────────────────────
# Plot 1 — Before vs After filtering
filter_df <- data.frame(
  Status = c("Before Filtering", "After Filtering"),
  Genes  = c(nrow(tcga_counts),
             nrow(tcga_counts_filtered))
)

p1 <- ggplot(filter_df,
             aes(x    = Status,
                 y    = Genes,
                 fill = Status)) +
  geom_bar(stat  = "identity",
           width = 0.5) +
  geom_text(aes(label = format(Genes, big.mark = ",")),
            vjust    = -0.5,
            size     = 5,
            fontface = "bold") +
  scale_fill_manual(values = c("Before Filtering" = "#FF9800",
                               "After Filtering"  = "#4CAF50")) +
  scale_y_continuous(limits = c(0, 22000),
                     labels = scales::comma) +
  labs(
    title = "Gene Filtering — Before vs After",
    x     = "",
    y     = "Number of Genes"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    legend.position = "none"
  )

# Plot 2 — Gene count distribution before filtering
count_means <- rowMeans(tcga_counts)

p2 <- ggplot(data.frame(MeanCount = count_means),
             aes(x = log2(MeanCount + 1))) +
  geom_histogram(bins  = 100,
                 fill  = "#2196F3",
                 color = "white",
                 alpha = 0.8) +
  geom_vline(xintercept = log2(10 + 1),
             color      = "red",
             linetype   = "dashed",
             linewidth  = 0.8) +
  labs(
    title    = "Gene Count Distribution — Before Filtering",
    subtitle = "Red line = filtering threshold",
    x        = "log2(Mean Count + 1)",
    y        = "Number of Genes"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size  = 14,
                                 face  = "bold",
                                 hjust = 0.5),
    plot.subtitle = element_text(size  = 11,
                                 hjust = 0.5,
                                 color = "gray40")
  )

# Plot 3 — Gene count distribution after filtering
count_means_filtered <- rowMeans(tcga_counts_filtered)

p3 <- ggplot(data.frame(MeanCount = count_means_filtered),
             aes(x = log2(MeanCount + 1))) +
  geom_histogram(bins  = 100,
                 fill  = "#4CAF50",
                 color = "white",
                 alpha = 0.8) +
  labs(
    title    = "Gene Count Distribution — After Filtering",
    subtitle = "Low expressed genes removed",
    x        = "log2(Mean Count + 1)",
    y        = "Number of Genes"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size  = 14,
                                 face  = "bold",
                                 hjust = 0.5),
    plot.subtitle = element_text(size  = 11,
                                 hjust = 0.5,
                                 color = "gray40")
  )

# ── Combine plots ─────────────────────────────────────────────
combined_plot <- grid.arrange(
  p1, p2, p3,
  ncol = 2,
  nrow = 2,
  top  = grid::textGrob(
    "TCGA HNSC — Gene Filtering QC",
    gp = grid::gpar(fontsize = 16,
                    fontface = "bold")
  )
)

# ── Save plot ─────────────────────────────────────────────────
ggsave(
  "QC_Gene_Filtering_TCGA.png",
  plot   = combined_plot,
  width  = 14,
  height = 12,
  dpi    = 300,
  bg     = "white"
)

message("\nPlot saved: QC_Gene_Filtering_TCGA.png")

# ── Final summary ─────────────────────────────────────────────
message("\n=== GENE FILTERING SUMMARY ===")
message(paste("Before filtering:", nrow(tcga_counts), "genes"))
message(paste("After filtering :", nrow(tcga_counts_filtered), "genes"))
message(paste("Genes removed   :",
              nrow(tcga_counts) - nrow(tcga_counts_filtered)))
message(paste("Samples kept    :", ncol(tcga_counts_filtered)))
message("\nReady for Step 1.3 — VST Normalization + PCA Plot!")




# ── Find Type 1 — All zero genes (466) ───────────────────────
message("=== TYPE 1 — ALL ZERO GENES ===")

zero_genes_list <- rownames(tcga_counts)[
  rowSums(tcga_counts) == 0]

message(paste("Total zero genes:", length(zero_genes_list)))
print(head(zero_genes_list, 20))

# ── Find Type 2 — Very low expression genes ───────────────────
message("\n=== TYPE 2 — VERY LOW EXPRESSION GENES ===")

# These are genes that:
# → Have some counts but NOT enough
# → Expressed in less than 29 samples with CPM > 1
# → Removed by filterByExpr but NOT all zero

# All removed genes
all_removed <- rownames(tcga_counts)[!keep_expr]
message(paste("Total removed genes:", length(all_removed)))

# Type 2 = removed but not all zero
type2_genes <- all_removed[!all_removed %in% zero_genes_list]
message(paste("Type 2 genes (low expression):",
              length(type2_genes)))

# ── Check Type 2 genes in detail ──────────────────────────────
message("\nType 2 genes — expression summary:")

type2_counts <- tcga_counts[type2_genes, ]

type2_summary <- data.frame(
  Gene         = type2_genes,
  Total_Counts = rowSums(type2_counts),
  Mean_Counts  = round(rowMeans(type2_counts), 2),
  Max_Counts   = apply(type2_counts, 1, max),
  Samples_expressed = rowSums(type2_counts > 0)
)

# Sort by total counts
type2_summary <- type2_summary[
  order(type2_summary$Total_Counts,
        decreasing = TRUE), ]

message("\nTop 20 Type 2 genes (highest total counts):")
print(head(type2_summary, 20))

message("\nBottom 20 Type 2 genes (lowest total counts):")
print(tail(type2_summary, 20))

# ── Summary statistics ────────────────────────────────────────
message("\n=== TYPE 2 SUMMARY ===")
message(paste("Total Type 2 genes      :", nrow(type2_summary)))
message(paste("Mean total counts       :",
              round(mean(type2_summary$Total_Counts), 2)))
message(paste("Max samples expressed   :",
              max(type2_summary$Samples_expressed)))
message(paste("Mean samples expressed  :",
              round(mean(type2_summary$Samples_expressed), 2)))

# ── Distribution of samples expressed ────────────────────────
message("\nHow many samples each Type 2 gene expressed in:")
print(table(type2_summary$Samples_expressed))

# ── Save removed genes to CSV ─────────────────────────────────
# Save Type 1 — zero genes
write.csv(
  data.frame(Gene = zero_genes_list,
             Type = "All_Zero"),
  "Removed_Type1_Zero_Genes.csv",
  row.names = FALSE
)

# Save Type 2 — low expression genes
write.csv(
  type2_summary,
  "Removed_Type2_Low_Expression_Genes.csv",
  row.names = FALSE
)

message("\nSaved:")
message("→ Removed_Type1_Zero_Genes.csv")
message("→ Removed_Type2_Low_Expression_Genes.csv")


# ── Check exact filterByExpr thresholds ───────────────────────
message("Checking filterByExpr thresholds...")

# Check what thresholds were used
keep_expr_details <- filterByExpr(
  tcga_counts,
  group         = tcga_metadata$Condition,
  min.count     = 10,    # minimum count per sample
  min.total.count = 15,  # minimum total count
  min.prop      = 0.7    # minimum proportion of samples
)

message(paste("Genes kept:", sum(keep_expr_details)))

# ── Check Type 2 genes threshold details ──────────────────────
message("\nChecking Type 2 genes in detail...")

type2_counts <- tcga_counts[type2_genes, ]

# For each Type 2 gene check why it failed
type2_check <- data.frame(
  Gene              = type2_genes,
  Total_Counts      = rowSums(type2_counts),
  Mean_Counts       = round(rowMeans(type2_counts), 2),
  Max_Counts        = apply(type2_counts, 1, max),
  Samples_gt_10     = rowSums(type2_counts >= 10),
  Samples_expressed = rowSums(type2_counts > 0)
)

type2_check <- type2_check[
  order(type2_check$Total_Counts,
        decreasing = TRUE), ]

message("\nWhy Type 2 genes failed threshold:")
message("(Need >= 10 counts in >= 29 samples)")
print(head(type2_check, 50))

# ── Summary ───────────────────────────────────────────────────
message("\n=== THRESHOLD SUMMARY ===")
message("filterByExpr threshold used:")
message("→ Min count per sample : 10")
message("→ Min total count      : 15")
message(paste("→ Min samples needed   :", 29,
              "(smallest group size)"))
message("\nType 2 genes failed because:")
message("→ Had some counts BUT")
message("→ Not enough samples had counts >= 10")
message(paste("→ Expressed in <", 29, "samples reliably"))


# ── Remove only zero genes (Type 1) ───────────────────────────
message("Removing only zero count genes...")
message(paste("Before:", nrow(tcga_counts), "genes"))

# Keep genes where rowSum > 0
keep_nonzero <- rowSums(tcga_counts) > 0
tcga_counts_filtered <- tcga_counts[keep_nonzero, ]

message(paste("After :", nrow(tcga_counts_filtered), "genes"))
message(paste("Removed:", sum(!keep_nonzero), "zero genes"))
message(paste("Samples:", ncol(tcga_counts_filtered)))

message("\nReady for Step 1.3 — VST Normalization + PCA Plot!")



# ══════════════════════════════════════════════════════════════
# STEP 1.3 — VST NORMALIZATION + PCA PLOT
# ══════════════════════════════════════════════════════════════

library(DESeq2)
library(ggplot2)
library(gridExtra)

# ── STEP 1: Create DESeq2 object ──────────────────────────────
message("Creating DESeq2 object...")

# Convert counts to integer matrix
counts_matrix <- as.matrix(tcga_counts_filtered)
mode(counts_matrix) <- "integer"

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = counts_matrix,
  colData   = tcga_metadata,
  design    = ~Condition
)

message(paste("DESeq2 object created:",
              nrow(dds), "genes x",
              ncol(dds), "samples"))

# ── STEP 2: VST Normalization ─────────────────────────────────
message("\nApplying VST normalization...")

vst_data <- vst(dds, blind = TRUE)

message("VST normalization complete!")

# Extract VST matrix
vst_matrix <- assay(vst_data)

message(paste("VST matrix dimensions:",
              nrow(vst_matrix), "genes x",
              ncol(vst_matrix), "samples"))

# ── STEP 3: PCA calculation ───────────────────────────────────
message("\nCalculating PCA...")

pca_result <- prcomp(t(vst_matrix),
                     scale. = FALSE)

# Calculate variance explained
pca_var     <- pca_result$sdev^2
pca_var_pct <- round(pca_var / sum(pca_var) * 100, 1)

message("Variance explained by each PC:")
message(paste("PC1:", pca_var_pct[1], "%"))
message(paste("PC2:", pca_var_pct[2], "%"))
message(paste("PC3:", pca_var_pct[3], "%"))
message(paste("PC4:", pca_var_pct[4], "%"))

# ── STEP 4: Prepare PCA data ──────────────────────────────────
pca_df <- data.frame(
  PC1       = pca_result$x[, 1],
  PC2       = pca_result$x[, 2],
  PC3       = pca_result$x[, 3],
  PC4       = pca_result$x[, 4],
  Condition = tcga_metadata$Condition,
  Site      = tcga_metadata$Primary_Site_Group,
  Barcode   = tcga_metadata$barcode
)

# ── STEP 5: Plot 1 — PCA colored by Condition ─────────────────
p1 <- ggplot(pca_df,
             aes(x     = PC1,
                 y     = PC2,
                 color = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  stat_ellipse(aes(group = Condition),
               level    = 0.95,
               linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#2196F3",
                                "Tumor"  = "#F44336")) +
  labs(
    title    = "PCA — Colored by Condition",
    subtitle = "Ellipses show 95% confidence interval",
    x        = paste0("PC1 (", pca_var_pct[1], "% variance)"),
    y        = paste0("PC2 (", pca_var_pct[2], "% variance)"),
    color    = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

# ── STEP 6: Plot 2 — PCA colored by Site ──────────────────────
site_colors <- c(
  "Tongue"              = "#E91E63",
  "Floor_of_Mouth"      = "#9C27B0",
  "Gum"                 = "#3F51B5",
  "Lip"                 = "#2196F3",
  "Cheek_Mucosa"        = "#009688",
  "Palate"              = "#FF9800",
  "Mouth_NOS"           = "#795548",
  "Other_and_ill_defined" = "#607D8B"
)

p2 <- ggplot(pca_df,
             aes(x     = PC1,
                 y     = PC2,
                 color = Site,
                 shape = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  scale_color_manual(values = site_colors) +
  scale_shape_manual(values = c("Normal" = 17,
                                "Tumor"  = 16)) +
  labs(
    title    = "PCA — Colored by Site",
    subtitle = "Shape = Condition (circle=Tumor, triangle=Normal)",
    x        = paste0("PC1 (", pca_var_pct[1], "% variance)"),
    y        = paste0("PC2 (", pca_var_pct[2], "% variance)"),
    color    = "Site",
    shape    = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

# ── STEP 7: Plot 3 — PC1 vs PC3 ───────────────────────────────
p3 <- ggplot(pca_df,
             aes(x     = PC1,
                 y     = PC3,
                 color = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  stat_ellipse(aes(group = Condition),
               level     = 0.95,
               linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#2196F3",
                                "Tumor"  = "#F44336")) +
  labs(
    title = "PCA — PC1 vs PC3",
    x     = paste0("PC1 (", pca_var_pct[1], "% variance)"),
    y     = paste0("PC3 (", pca_var_pct[3], "% variance)"),
    color = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    legend.position = "right"
  )

# ── STEP 8: Plot 4 — Scree plot ───────────────────────────────
scree_df <- data.frame(
  PC      = paste0("PC", 1:10),
  Variance = pca_var_pct[1:10]
)

scree_df$PC <- factor(scree_df$PC,
                      levels = paste0("PC", 1:10))

p4 <- ggplot(scree_df,
             aes(x = PC,
                 y = Variance)) +
  geom_bar(stat  = "identity",
           fill  = "#4CAF50",
           width = 0.6) +
  geom_line(aes(group = 1),
            color    = "red",
            linewidth = 0.8) +
  geom_point(color = "red",
             size  = 3) +
  geom_text(aes(label = paste0(Variance, "%")),
            vjust    = -0.5,
            size     = 3.5,
            fontface = "bold") +
  labs(
    title    = "Scree Plot — Variance Explained",
    subtitle = "How much each PC explains",
    x        = "Principal Component",
    y        = "Variance Explained (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size  = 14,
                                 face  = "bold",
                                 hjust = 0.5),
    plot.subtitle = element_text(size  = 11,
                                 hjust = 0.5,
                                 color = "gray40")
  )

# ── STEP 9: Combine all plots ─────────────────────────────────
combined_plot <- grid.arrange(
  p1, p2, p3, p4,
  ncol = 2,
  nrow = 2,
  top  = grid::textGrob(
    "TCGA HNSC — PCA Quality Control",
    gp = grid::gpar(fontsize = 16,
                    fontface = "bold")
  )
)

# ── STEP 10: Save plot ────────────────────────────────────────
ggsave(
  "QC_PCA_TCGA.png",
  plot   = combined_plot,
  width  = 16,
  height = 14,
  dpi    = 300,
  bg     = "white"
)

message("Plot saved: QC_PCA_TCGA.png")

# ── STEP 11: Check for outliers ───────────────────────────────
message("\n=== OUTLIER CHECK ===")

# Samples far from group center are outliers
# Check PC1 and PC2 values

# Normal samples
normal_pc1 <- pca_df$PC1[pca_df$Condition == "Normal"]
normal_pc2 <- pca_df$PC2[pca_df$Condition == "Normal"]

# Tumor samples
tumor_pc1 <- pca_df$PC1[pca_df$Condition == "Tumor"]
tumor_pc2 <- pca_df$PC2[pca_df$Condition == "Tumor"]

# Find outliers — samples beyond 3 standard deviations
find_outliers <- function(values, names, threshold = 3) {
  mean_val <- mean(values)
  sd_val   <- sd(values)
  outlier_idx <- abs(values - mean_val) > threshold * sd_val
  return(names[outlier_idx])
}

normal_outliers <- find_outliers(
  normal_pc1,
  pca_df$Barcode[pca_df$Condition == "Normal"]
)

tumor_outliers <- find_outliers(
  tumor_pc1,
  pca_df$Barcode[pca_df$Condition == "Tumor"]
)

message(paste("Normal outliers:", length(normal_outliers)))
if (length(normal_outliers) > 0) print(normal_outliers)

message(paste("Tumor outliers:", length(tumor_outliers)))
if (length(tumor_outliers) > 0) print(tumor_outliers)

if (length(normal_outliers) == 0 &
    length(tumor_outliers)  == 0) {
  message("No outliers detected! ✅")
}

# ── STEP 12: Summary ──────────────────────────────────────────
message("\n=== PCA SUMMARY ===")
message(paste("PC1 variance:", pca_var_pct[1], "%"))
message(paste("PC2 variance:", pca_var_pct[2], "%"))
message(paste("Total variance PC1+PC2:",
              pca_var_pct[1] + pca_var_pct[2], "%"))
message("\nWhat to look for in plot:")
message("→ Normal and Tumor should separate on PC1")
message("→ No batch effects visible")
message("→ No outlier samples far from group")
message("\nReady for Step 1.4 — Correlation Heatmap!")


# ══════════════════════════════════════════════════════════════
# GENE FILTERING — Remove Zero + Low Expression Genes
# ══════════════════════════════════════════════════════════════

message("=== COMPLETE GENE FILTERING ===")
message(paste("Before filtering:",
              nrow(tcga_counts_filtered), "genes x",
              ncol(tcga_counts_filtered), "samples"))

# ── Apply filterByExpr ────────────────────────────────────────
# This removes both zero AND low expression genes
keep_expr <- filterByExpr(
  tcga_counts_filtered,
  group = tcga_metadata$Condition
)

message(paste("Genes passing filterByExpr:", sum(keep_expr)))
message(paste("Genes removed:", sum(!keep_expr)))

# Apply filter
tcga_counts_filtered2 <- tcga_counts_filtered[keep_expr, ]

message(paste("\nAfter filtering:",
              nrow(tcga_counts_filtered2), "genes x",
              ncol(tcga_counts_filtered2), "samples"))

# ── Summary ───────────────────────────────────────────────────
message("\n=== FILTERING SUMMARY ===")
message(paste("Original genes    :", nrow(tcga_counts)))
message(paste("After zero removal:", nrow(tcga_counts_filtered)))
message(paste("After filterByExpr:", nrow(tcga_counts_filtered2)))
message(paste("Total removed     :",
              nrow(tcga_counts) - nrow(tcga_counts_filtered2)))
message(paste("Samples kept      :",
              ncol(tcga_counts_filtered2)))

# ── Now redo VST + PCA with filtered data ─────────────────────
message("\nRedoing VST normalization with filtered data...")

# Convert to integer matrix
counts_matrix2 <- as.matrix(tcga_counts_filtered2)
mode(counts_matrix2) <- "integer"

# Create DESeq2 object
dds2 <- DESeqDataSetFromMatrix(
  countData = counts_matrix2,
  colData   = tcga_metadata,
  design    = ~Condition
)

# VST normalization
vst_data2 <- vst(dds2, blind = TRUE)
vst_matrix2 <- assay(vst_data2)

message("VST normalization complete!")

# ── PCA calculation ───────────────────────────────────────────
message("Calculating PCA...")

pca_result2 <- prcomp(t(vst_matrix2),
                      scale. = FALSE)

pca_var2     <- pca_result2$sdev^2
pca_var_pct2 <- round(pca_var2 / sum(pca_var2) * 100, 1)

message(paste("PC1:", pca_var_pct2[1], "%"))
message(paste("PC2:", pca_var_pct2[2], "%"))
message(paste("PC3:", pca_var_pct2[3], "%"))

# ── Prepare PCA dataframe ─────────────────────────────────────
pca_df2 <- data.frame(
  PC1       = pca_result2$x[, 1],
  PC2       = pca_result2$x[, 2],
  PC3       = pca_result2$x[, 3],
  PC4       = pca_result2$x[, 4],
  Condition = tcga_metadata$Condition,
  Site      = tcga_metadata$Primary_Site_Group,
  Barcode   = tcga_metadata$barcode
)

# ── Plot 1 — PCA by Condition ─────────────────────────────────
p1 <- ggplot(pca_df2,
             aes(x     = PC1,
                 y     = PC2,
                 color = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  stat_ellipse(aes(group = Condition),
               level     = 0.95,
               linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#2196F3",
                                "Tumor"  = "#F44336")) +
  labs(
    title    = "PCA — Colored by Condition",
    subtitle = "After complete gene filtering",
    x        = paste0("PC1 (",
                      pca_var_pct2[1], "% variance)"),
    y        = paste0("PC2 (",
                      pca_var_pct2[2], "% variance)"),
    color    = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

# ── Plot 2 — PCA by Site ──────────────────────────────────────
site_colors <- c(
  "Tongue"                = "#E91E63",
  "Floor_of_Mouth"        = "#9C27B0",
  "Gum"                   = "#3F51B5",
  "Lip"                   = "#2196F3",
  "Cheek_Mucosa"          = "#009688",
  "Palate"                = "#FF9800",
  "Mouth_NOS"             = "#795548",
  "Other_and_ill_defined" = "#607D8B"
)

p2 <- ggplot(pca_df2,
             aes(x     = PC1,
                 y     = PC2,
                 color = Site,
                 shape = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  scale_color_manual(values = site_colors) +
  scale_shape_manual(values = c("Normal" = 17,
                                "Tumor"  = 16)) +
  labs(
    title    = "PCA — Colored by Site",
    subtitle = "After complete gene filtering",
    x        = paste0("PC1 (",
                      pca_var_pct2[1], "% variance)"),
    y        = paste0("PC2 (",
                      pca_var_pct2[2], "% variance)"),
    color    = "Site",
    shape    = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

# ── Plot 3 — PC1 vs PC3 ───────────────────────────────────────
p3 <- ggplot(pca_df2,
             aes(x     = PC1,
                 y     = PC3,
                 color = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  stat_ellipse(aes(group = Condition),
               level     = 0.95,
               linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#2196F3",
                                "Tumor"  = "#F44336")) +
  labs(
    title = "PCA — PC1 vs PC3",
    x     = paste0("PC1 (",
                   pca_var_pct2[1], "% variance)"),
    y     = paste0("PC3 (",
                   pca_var_pct2[3], "% variance)"),
    color = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    legend.position = "right"
  )

# ── Plot 4 — Scree plot ───────────────────────────────────────
scree_df2 <- data.frame(
  PC       = factor(paste0("PC", 1:10),
                    levels = paste0("PC", 1:10)),
  Variance = pca_var_pct2[1:10]
)

p4 <- ggplot(scree_df2,
             aes(x = PC,
                 y = Variance)) +
  geom_bar(stat  = "identity",
           fill  = "#4CAF50",
           width = 0.6) +
  geom_line(aes(group = 1),
            color     = "red",
            linewidth = 0.8) +
  geom_point(color = "red",
             size  = 3) +
  geom_text(aes(label = paste0(Variance, "%")),
            vjust    = -0.5,
            size     = 3.5,
            fontface = "bold") +
  labs(
    title    = "Scree Plot — Variance Explained",
    subtitle = "After complete gene filtering",
    x        = "Principal Component",
    y        = "Variance Explained (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title    = element_text(size  = 14,
                                 face  = "bold",
                                 hjust = 0.5),
    plot.subtitle = element_text(size  = 11,
                                 hjust = 0.5,
                                 color = "gray40")
  )

# ── Combine all plots ─────────────────────────────────────────
combined_plot2 <- grid.arrange(
  p1, p2, p3, p4,
  ncol = 2,
  nrow = 2,
  top  = grid::textGrob(
    "TCGA HNSC — PCA After Complete Gene Filtering",
    gp = grid::gpar(fontsize = 16,
                    fontface = "bold")
  )
)

# ── Save plot ─────────────────────────────────────────────────
ggsave(
  "QC_PCA_TCGA_Filtered.png",
  plot   = combined_plot2,
  width  = 16,
  height = 14,
  dpi    = 300,
  bg     = "white"
)

message("\nPlot saved: QC_PCA_TCGA_Filtered.png")

# ── Outlier check ─────────────────────────────────────────────
message("\n=== OUTLIER CHECK ===")

find_outliers <- function(values, names, threshold = 3) {
  mean_val    <- mean(values)
  sd_val      <- sd(values)
  outlier_idx <- abs(values - mean_val) > threshold * sd_val
  return(names[outlier_idx])
}

normal_outliers <- find_outliers(
  pca_df2$PC1[pca_df2$Condition == "Normal"],
  pca_df2$Barcode[pca_df2$Condition == "Normal"]
)

tumor_outliers <- find_outliers(
  pca_df2$PC1[pca_df2$Condition == "Tumor"],
  pca_df2$Barcode[pca_df2$Condition == "Tumor"]
)

message(paste("Normal outliers:", length(normal_outliers)))
if (length(normal_outliers) > 0) print(normal_outliers)

message(paste("Tumor outliers:", length(tumor_outliers)))
if (length(tumor_outliers) > 0) print(tumor_outliers)

if (length(normal_outliers) == 0 &
    length(tumor_outliers)  == 0) {
  message("No outliers detected")
} else {
  message("\nThese samples may need to be removed!")
}

# ── Final summary ─────────────────────────────────────────────
message("\n=== FINAL FILTERING SUMMARY ===")
message(paste("Original genes      :", nrow(tcga_counts)))
message(paste("After zero removal  :", nrow(tcga_counts_filtered)))
message(paste("After filterByExpr  :",
              nrow(tcga_counts_filtered2)))
message(paste("Total genes removed :",
              nrow(tcga_counts) -
                nrow(tcga_counts_filtered2)))
message(paste("Samples             :",
              ncol(tcga_counts_filtered2)))
message("\nReady for Step 1.4 — Correlation Heatmap!")


# ── Check current status ───────────────────────────────────────
message("Current filtered data status:")
message(paste("Genes  :", nrow(tcga_counts_filtered2)))
message(paste("Samples:", ncol(tcga_counts_filtered2)))

message("\nVST matrix status:")
message(paste("VST genes  :", nrow(vst_matrix2)))
message(paste("VST samples:", ncol(vst_matrix2)))

message("\nOutlier check results:")
message(paste("Normal outliers:", length(normal_outliers)))
message(paste("Tumor outliers :", length(tumor_outliers)))


# ── Check which 2 tumor samples are outliers ──────────────────
message("Checking tumor outliers...")
message("Outlier barcodes:")
print(tumor_outliers)

# Check their metadata
outlier_meta <- tcga_metadata %>%
  filter(barcode %in% tumor_outliers)

message("\nOutlier sample details:")
print(outlier_meta[, c("barcode",
                       "Condition",
                       "Primary_Site_Group",
                       "tissue_or_organ_of_origin",
                       "sample_type")])

# Check their library sizes
message("\nOutlier library sizes:")
print(colSums(tcga_counts_filtered2[, tumor_outliers]))

# Check their PC values
message("\nOutlier PC values:")
print(pca_df2[pca_df2$Barcode %in% tumor_outliers,
              c("Barcode", "PC1", "PC2",
                "PC3", "Condition", "Site")])

# Compare to group mean
message("\nMean PC1 for all Tumor samples:")
print(round(mean(pca_df2$PC1[
  pca_df2$Condition == "Tumor"]), 2))

message("PC1 values of outliers:")
print(pca_df2$PC1[pca_df2$Barcode %in% tumor_outliers])

## outliers detect 2 tumor sample TCGA-CN-6017-01A-11R-1686-07, TCGA-CV-5971-01A-11R-1686-07


# ── Since outliers were kept ───────────────────────────────────
# tcga_metadata_clean = tcga_metadata (same thing)
tcga_metadata_clean <- tcga_metadata
tcga_counts_clean   <- tcga_counts_filtered2

message("Using original metadata with all 304 samples:")
message(paste("Samples:", nrow(tcga_metadata_clean)))
message(paste("Genes  :", nrow(tcga_counts_clean)))
message(paste("Validation:",
              all(colnames(tcga_counts_clean) ==
                    tcga_metadata_clean$barcode)))


# ══════════════════════════════════════════════════════════════
# STEP 1.4 — SAMPLE CORRELATION HEATMAP
# ══════════════════════════════════════════════════════════════

library(pheatmap)
library(RColorBrewer)

message("Creating Sample Correlation Heatmap...")

# ── Calculate sample correlations ─────────────────────────────
# Using VST normalized matrix
message("Calculating Pearson correlations...")

sample_cors <- cor(vst_matrix2,
                   method = "pearson")

message(paste("Correlation matrix dimensions:",
              nrow(sample_cors), "x",
              ncol(sample_cors)))

# ── Check correlation values ──────────────────────────────────
message("\nCorrelation summary:")
message(paste("Min correlation :",
              round(min(sample_cors), 4)))
message(paste("Max correlation :",
              round(max(sample_cors), 4)))
message(paste("Mean correlation:",
              round(mean(sample_cors), 4)))

# ── Prepare annotation for heatmap ───────────────────────────
annotation_col <- data.frame(
  Condition = tcga_metadata_clean$Condition,
  Site      = tcga_metadata_clean$Primary_Site_Group,
  row.names = colnames(vst_matrix2)
)

# ── Define colors ─────────────────────────────────────────────
ann_colors <- list(
  Condition = c(
    "Normal" = "#2196F3",
    "Tumor"  = "#F44336"
  ),
  Site = c(
    "Tongue"                = "#E91E63",
    "Floor_of_Mouth"        = "#9C27B0",
    "Gum"                   = "#3F51B5",
    "Lip"                   = "#2196F3",
    "Cheek_Mucosa"          = "#009688",
    "Palate"                = "#FF9800",
    "Mouth_NOS"             = "#795548",
    "Other_and_ill_defined" = "#607D8B"
  )
)

# ── Plot heatmap ──────────────────────────────────────────────
message("Plotting correlation heatmap...")

png("QC_Correlation_Heatmap_TCGA.png",
    width  = 14,
    height = 12,
    units  = "in",
    res    = 300,
    bg     = "white")

pheatmap(
  sample_cors,
  annotation_col    = annotation_col,
  annotation_row    = annotation_col,
  annotation_colors = ann_colors,
  color             = colorRampPalette(
    rev(brewer.pal(9, "RdYlBu")))(100),
  show_rownames     = FALSE,
  show_colnames     = FALSE,
  clustering_method = "ward.D2",
  main              = "Sample Correlation Heatmap — TCGA HNSC",
  fontsize          = 10,
  border_color      = NA
)

dev.off()
message("Plot saved: QC_Correlation_Heatmap_TCGA.png")

# ── Check within group correlations ───────────────────────────
message("\n=== CORRELATION ANALYSIS ===")

# Normal vs Normal correlation
normal_samples <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Normal"]

normal_cors <- sample_cors[normal_samples, normal_samples]
diag(normal_cors) <- NA  # Remove self correlation

message(paste("Normal vs Normal mean correlation:",
              round(mean(normal_cors, na.rm = TRUE), 4)))

# Tumor vs Tumor correlation
tumor_samples <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Tumor"]

tumor_cors <- sample_cors[tumor_samples, tumor_samples]
diag(tumor_cors) <- NA

message(paste("Tumor vs Tumor mean correlation:",
              round(mean(tumor_cors, na.rm = TRUE), 4)))

# Normal vs Tumor correlation
normal_tumor_cors <- sample_cors[normal_samples, tumor_samples]

message(paste("Normal vs Tumor mean correlation:",
              round(mean(normal_tumor_cors, na.rm = TRUE), 4)))

# ── Find low correlation samples ──────────────────────────────
message("\n=== LOW CORRELATION SAMPLES ===")

# Mean correlation of each sample with all others
mean_sample_cors <- rowMeans(sample_cors)

# Find samples with low mean correlation
low_cor_threshold <- 0.85
low_cor_samples   <- names(mean_sample_cors[
  mean_sample_cors < low_cor_threshold])

message(paste("Samples with mean correlation < 0.85:",
              length(low_cor_samples)))

if (length(low_cor_samples) > 0) {
  message("Low correlation samples:")
  low_cor_df <- data.frame(
    Barcode     = low_cor_samples,
    Mean_Cor    = round(mean_sample_cors[low_cor_samples], 4),
    Condition   = tcga_metadata_clean$Condition[
      tcga_metadata_clean$barcode %in% low_cor_samples],
    Site        = tcga_metadata_clean$Primary_Site_Group[
      tcga_metadata_clean$barcode %in% low_cor_samples]
  )
  print(low_cor_df)
} else {
  message("All samples have good correlation ✅")
}

# ── Summary ───────────────────────────────────────────────────
message("\n=== CORRELATION HEATMAP SUMMARY ===")
message(paste("Total samples      :", ncol(vst_matrix2)))
message(paste("Normal-Normal cor  :",
              round(mean(normal_cors,
                         na.rm = TRUE), 4)))
message(paste("Tumor-Tumor cor    :",
              round(mean(tumor_cors,
                         na.rm = TRUE), 4)))
message(paste("Normal-Tumor cor   :",
              round(mean(normal_tumor_cors,
                         na.rm = TRUE), 4)))
message(paste("Low cor samples    :",
              length(low_cor_samples)))

# ── Investigate 25 low correlation samples ────────────────────
message("Investigating low correlation samples...")

# Get details of low correlation samples
low_cor_details <- data.frame(
  Barcode    = low_cor_samples,
  Mean_Cor   = round(mean_sample_cors[low_cor_samples], 4)
)

# Add metadata
low_cor_details <- low_cor_details %>%
  left_join(
    tcga_metadata_clean[, c("barcode",
                            "Condition",
                            "Primary_Site_Group",
                            "tissue_or_organ_of_origin")],
    by = c("Barcode" = "barcode")
  )

# Sort by correlation
low_cor_details <- low_cor_details[
  order(low_cor_details$Mean_Cor), ]

message("\nAll 25 low correlation samples:")
print(low_cor_details)

message("\nCondition breakdown of low cor samples:")
print(table(low_cor_details$Condition))

message("\nSite breakdown of low cor samples:")
print(table(low_cor_details$Primary_Site_Group))

message("\nLowest 5 correlation samples:")
print(head(low_cor_details, 5))




# ── Fix batch extraction ───────────────────────────────────────
message("Fixing batch extraction...")

# TCGA barcode structure:
# TCGA-CV-6939-11A-01R-1915-07
#                       ↑
#                    Plate ID = batch

# Extract correct plate ID (2nd to last field)
tcga_metadata_clean <- tcga_metadata_clean %>%
  mutate(
    # Split barcode and get plate ID
    Plate_Batch = sapply(
      strsplit(barcode, "-"),
      function(x) {
        # Get second to last element
        if (length(x) >= 2) {
          return(x[length(x) - 1])
        } else {
          return(NA)
        }
      }
    )
  )

message("\nPlate Batch breakdown:")
print(table(tcga_metadata_clean$Plate_Batch))

message("\nPlate Batch by Condition:")
print(table(tcga_metadata_clean$Plate_Batch,
            tcga_metadata_clean$Condition))

# ── Redo PCA with correct batch ───────────────────────────────
pca_df_batch2 <- pca_df2
pca_df_batch2$Batch     <- tcga_metadata_clean$Plate_Batch
pca_df_batch2$Condition <- tcga_metadata_clean$Condition

# ── Plot PCA by batch ─────────────────────────────────────────
p_batch2 <- ggplot(pca_df_batch2,
                   aes(x     = PC1,
                       y     = PC2,
                       color = Batch,
                       shape = Condition)) +
  geom_point(size  = 3,
             alpha = 0.8) +
  scale_shape_manual(values = c("Normal" = 17,
                                "Tumor"  = 16)) +
  labs(
    title    = "PCA — Colored by Plate Batch",
    subtitle = "Check if samples cluster by batch",
    x        = paste0("PC1 (",
                      pca_var_pct2[1], "% variance)"),
    y        = paste0("PC2 (",
                      pca_var_pct2[2], "% variance)"),
    color    = "Plate Batch",
    shape    = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

ggsave(
  "QC_PCA_Batch_Fixed_TCGA.png",
  plot   = p_batch2,
  width  = 14,
  height = 10,
  dpi    = 300,
  bg     = "white"
)

message("Fixed batch PCA saved: QC_PCA_Batch_Fixed_TCGA.png")




# ══════════════════════════════════════════════════════════════
# FINAL CORRECTED CUSTOM GENE FILTERING
# ══════════════════════════════════════════════════════════════

message("=== FINAL CUSTOM GENE FILTERING ===")

# ── Get Normal and Tumor barcodes ─────────────────────────────
normal_barcodes <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Normal"]

tumor_barcodes <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Tumor"]

# ── Separate count matrices ───────────────────────────────────
normal_counts <- tcga_counts_filtered[,
                                      normal_barcodes,
                                      drop = FALSE]
tumor_counts  <- tcga_counts_filtered[,
                                      tumor_barcodes,
                                      drop = FALSE]

n_normal <- ncol(normal_counts)  # 29
n_tumor  <- ncol(tumor_counts)   # 275

message(paste("Normal samples:", n_normal))
message(paste("Tumor samples :", n_tumor))

# ── Calculate counts above and below 10 ───────────────────────
message("\nCalculating thresholds...")

# How many samples have count >= 10
normal_above10 <- rowSums(normal_counts >= 10)
tumor_above10  <- rowSums(tumor_counts  >= 10)

# How many samples have count < 10
normal_below10 <- rowSums(normal_counts < 10)
tumor_below10  <- rowSums(tumor_counts  < 10)

# Percentage above 10
normal_pct_above10 <- normal_above10 / n_normal * 100
tumor_pct_above10  <- tumor_above10  / n_tumor  * 100

# ══════════════════════════════════════════════════════════════
# DEFINE ALL RULES
# ══════════════════════════════════════════════════════════════

# Rule 1 — Both Expressed:
# >= 50% Normal AND >= 50% Tumor have count >= 10
both_expressed <- normal_pct_above10 >= 50 &
  tumor_pct_above10  >= 50

# Rule 2 — Normal Specific (50% based):
# >= 50% Normal have count >= 10
# AND < 50% Tumor have count >= 10
normal_specific_50 <- normal_pct_above10 >= 50 &
  tumor_pct_above10  <  50

# Rule 3 — Tumor Specific (50% based):
# < 50% Normal have count >= 10
# AND >= 50% Tumor have count >= 10
tumor_specific_50 <- normal_pct_above10 <  50 &
  tumor_pct_above10  >= 50

# Rule 4 — Tumor Specific STRICT (NEW):
# EACH Normal sample has count < 10 (ALL normal < 10)
# AND EACH Tumor sample has count >= 10 (ALL tumor >= 10)
tumor_specific_strict <- normal_below10 == n_normal &
  tumor_above10  == n_tumor

# Rule 5 — Normal Specific STRICT (NEW):
# EACH Tumor sample has count < 10 (ALL tumor < 10)
# AND EACH Normal sample has count >= 10 (ALL normal >= 10)
normal_specific_strict <- tumor_below10  == n_tumor &
  normal_above10 == n_normal

# Rule 6 — REMOVE:
# < 50% Normal AND < 50% Tumor have count >= 10
remove_gene <- normal_pct_above10 < 50 &
  tumor_pct_above10  < 50

# ── Combine all KEEP rules ────────────────────────────────────
keep_custom <- both_expressed       |
  normal_specific_50   |
  tumor_specific_50    |
  tumor_specific_strict|
  normal_specific_strict

# ── Gene category assignment ──────────────────────────────────
gene_category <- case_when(
  tumor_specific_strict  ~ "Tumor_Specific_Strict",
  normal_specific_strict ~ "Normal_Specific_Strict",
  both_expressed         ~ "Both_Expressed",
  normal_specific_50     ~ "Normal_Specific",
  tumor_specific_50      ~ "Tumor_Specific",
  remove_gene            ~ "Removed",
  TRUE                   ~ "CHECK"
)

# ── Create gene summary ───────────────────────────────────────
gene_summary_final <- data.frame(
  Gene                  = rownames(tcga_counts_filtered),
  Normal_pct_above10    = round(normal_pct_above10, 2),
  Tumor_pct_above10     = round(tumor_pct_above10,  2),
  Normal_above10        = normal_above10,
  Tumor_above10         = tumor_above10,
  Normal_below10        = normal_below10,
  Tumor_below10         = tumor_below10,
  Category              = gene_category
)

# ── Print breakdown ───────────────────────────────────────────
message("\n=== GENE CATEGORY BREAKDOWN ===")
print(table(gene_summary_final$Category))

# Safety check
check_count <- sum(gene_summary_final$Category == "CHECK")
if (check_count > 0) {
  message(paste("WARNING:", check_count,
                "genes not categorized!"))
} else {
  message("All genes correctly categorized ✅")
}

# ── Apply filter ──────────────────────────────────────────────
tcga_counts_custom <- tcga_counts_filtered[keep_custom, ]

message(paste("\nBefore filtering:",
              nrow(tcga_counts_filtered), "genes"))
message(paste("After filtering :",
              nrow(tcga_counts_custom), "genes"))
message(paste("Genes removed   :", sum(remove_gene)))
message(paste("Samples         :", ncol(tcga_counts_custom)))

# ── Show examples of strict category genes ────────────────────
message("\n=== STRICT CATEGORY EXAMPLES ===")

message("\nTumor Specific STRICT genes:")
message("(ALL Normal < 10 AND ALL Tumor >= 10)")
ts_strict <- gene_summary_final %>%
  filter(Category == "Tumor_Specific_Strict")
print(ts_strict[, c("Gene",
                    "Normal_pct_above10",
                    "Tumor_pct_above10",
                    "Normal_above10",
                    "Tumor_above10")])

message("\nNormal Specific STRICT genes:")
message("(ALL Tumor < 10 AND ALL Normal >= 10)")
ns_strict <- gene_summary_final %>%
  filter(Category == "Normal_Specific_Strict")
print(ns_strict[, c("Gene",
                    "Normal_pct_above10",
                    "Tumor_pct_above10",
                    "Normal_above10",
                    "Tumor_above10")])

# ── Save summary ──────────────────────────────────────────────
write.csv(
  gene_summary_final,
  "Custom_Gene_Filtering_Final_Summary.csv",
  row.names = FALSE
)
message("\nSaved: Custom_Gene_Filtering_Final_Summary.csv")

# ── Plot ──────────────────────────────────────────────────────
# Plot 1 — Category breakdown
category_df <- as.data.frame(
  table(gene_summary_final$Category))
colnames(category_df) <- c("Category", "Count")

p1 <- ggplot(category_df,
             aes(x    = reorder(Category, Count),
                 y    = Count,
                 fill = Category)) +
  geom_bar(stat  = "identity",
           width = 0.6) +
  geom_text(aes(label = format(Count,
                               big.mark = ",")),
            hjust    = -0.2,
            size     = 4,
            fontface = "bold") +
  scale_fill_manual(values = c(
    "Both_Expressed"        = "#4CAF50",
    "Normal_Specific"       = "#2196F3",
    "Normal_Specific_Strict"= "#0D47A1",
    "Tumor_Specific"        = "#F44336",
    "Tumor_Specific_Strict" = "#B71C1C",
    "Removed"               = "#9E9E9E"
  )) +
  coord_flip() +
  scale_y_continuous(
    limits = c(0, max(category_df$Count) * 1.15),
    labels = scales::comma) +
  labs(
    title    = "Final Custom Gene Filtering",
    subtitle = "With strict 100% and flexible 50% rules",
    x        = "Gene Category",
    y        = "Number of Genes"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "none"
  )

# Plot 2 — Scatter plot
p2 <- ggplot(gene_summary_final,
             aes(x     = Normal_pct_above10,
                 y     = Tumor_pct_above10,
                 color = Category)) +
  geom_point(size  = 0.8,
             alpha = 0.6) +
  geom_hline(yintercept = 50,
             linetype   = "dashed",
             color      = "black",
             linewidth  = 0.8) +
  geom_vline(xintercept = 50,
             linetype   = "dashed",
             color      = "black",
             linewidth  = 0.8) +
  scale_color_manual(values = c(
    "Both_Expressed"         = "#4CAF50",
    "Normal_Specific"        = "#2196F3",
    "Normal_Specific_Strict" = "#0D47A1",
    "Tumor_Specific"         = "#F44336",
    "Tumor_Specific_Strict"  = "#B71C1C",
    "Removed"                = "#9E9E9E"
  )) +
  annotate("text", x = 75, y = 75,
           label    = "Both\nExpressed",
           color    = "#4CAF50",
           size     = 3.5,
           fontface = "bold") +
  annotate("text", x = 10, y = 90,
           label    = "Tumor\nSpecific",
           color    = "#F44336",
           size     = 3.5,
           fontface = "bold") +
  annotate("text", x = 75, y = 10,
           label    = "Normal\nSpecific",
           color    = "#2196F3",
           size     = 3.5,
           fontface = "bold") +
  annotate("text", x = 15, y = 25,
           label    = "Removed",
           color    = "#9E9E9E",
           size     = 3.5,
           fontface = "bold") +
  labs(
    title    = "Gene Expression Pattern — Normal vs Tumor",
    subtitle = "Dark = Strict (100%), Light = Flexible (50%)",
    x        = "% Normal samples with count >= 10",
    y        = "% Tumor samples with count >= 10",
    color    = "Category"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

# ── Combine and save ──────────────────────────────────────────
combined_plot <- grid.arrange(
  p1, p2,
  ncol = 2,
  top  = grid::textGrob(
    "TCGA HNSC — Final Custom Gene Filtering",
    gp = grid::gpar(fontsize = 16,
                    fontface = "bold")
  )
)

ggsave(
  "QC_Custom_Gene_Filtering_Final_TCGA.png",
  plot   = combined_plot,
  width  = 16,
  height = 10,
  dpi    = 300,
  bg     = "white"
)

message("Plot saved: QC_Custom_Gene_Filtering_Final_TCGA.png")

# ── Final summary ─────────────────────────────────────────────
message("\n=== FINAL SUMMARY ===")
message(paste("Original genes          :",
              nrow(tcga_counts_filtered)))
message(paste("Both expressed          :",
              sum(both_expressed)))
message(paste("Normal specific (50%)   :",
              sum(normal_specific_50)))
message(paste("Normal specific (strict):",
              sum(normal_specific_strict)))
message(paste("Tumor specific  (50%)   :",
              sum(tumor_specific_50)))
message(paste("Tumor specific  (strict):",
              sum(tumor_specific_strict)))
message(paste("Total genes KEPT        :",
              sum(keep_custom)))
message(paste("Total genes REMOVED     :",
              sum(remove_gene)))
message(paste("Samples                 :",
              ncol(tcga_counts_custom)))
message("\nReady for VST + PCA!")





# ── Show final filtered count matrix ───────────────────────────
message("=== FINAL FILTERED COUNT MATRIX ===")

message(paste("Dimensions:",
              nrow(tcga_counts_custom), "genes x",
              ncol(tcga_counts_custom), "samples"))

# Show first 10 rows, first 5 columns
message("\nFirst 10 genes, first 5 samples:")
print(tcga_counts_custom[1:10, 1:5])

# Show structure
message("\nStructure summary:")
str(tcga_counts_custom[1:5, 1:5])

# Show row names (gene IDs)
message("\nFirst 20 gene IDs in filtered matrix:")
print(rownames(tcga_counts_custom)[1:20])

# Show column names (sample barcodes)
message("\nFirst 5 sample barcodes:")
print(colnames(tcga_counts_custom)[1:5])

# Summary statistics
message("\n=== SUMMARY STATISTICS ===")
message(paste("Total genes  :", nrow(tcga_counts_custom)))
message(paste("Total samples:", ncol(tcga_counts_custom)))
message(paste("Min value    :", min(tcga_counts_custom)))
message(paste("Max value    :", max(tcga_counts_custom)))
message(paste("Mean value   :",
              round(mean(as.matrix(tcga_counts_custom)), 2)))

# Check by category
message("\n=== BREAKDOWN BY CATEGORY ===")
for (cat in c("Both_Expressed", "Normal_Specific",
              "Tumor_Specific")) {
  cat_genes <- gene_summary_final$Gene[
    gene_summary_final$Category == cat]
  message(paste(cat, ":", length(cat_genes), "genes"))
}

# ── Save the filtered count matrix ─────────────────────────────
write.csv(
  tcga_counts_custom,
  "TCGA_HNSC_Custom_Filtered_Counts.csv",
  row.names = TRUE
)
message("\nSaved: TCGA_HNSC_Custom_Filtered_Counts.csv")

# Also save corresponding metadata
write.csv(
  tcga_metadata_clean,
  "TCGA_HNSC_Custom_Filtered_Metadata.csv",
  row.names = FALSE
)
message("Saved: TCGA_HNSC_Custom_Filtered_Metadata.csv")




# ══════════════════════════════════════════════════════════════
# VST NORMALIZATION + PCA — Custom Filtered Data (15,391 genes)
# ══════════════════════════════════════════════════════════════

library(DESeq2)
library(ggplot2)
library(gridExtra)

# ── STEP 1: Create DESeq2 object ──────────────────────────────
message("Creating DESeq2 object with custom filtered genes...")

# Convert counts to integer matrix
counts_matrix3 <- as.matrix(tcga_counts_custom)
mode(counts_matrix3) <- "integer"

# Create DESeq2 object
dds3 <- DESeqDataSetFromMatrix(
  countData = counts_matrix3,
  colData   = tcga_metadata_clean,
  design    = ~Condition
)

message(paste("DESeq2 object created:",
              nrow(dds3), "genes x",
              ncol(dds3), "samples"))

# ── STEP 2: VST Normalization ─────────────────────────────────
message("\nApplying VST normalization...")

vst_data3 <- vst(dds3, blind = TRUE)
vst_matrix3 <- assay(vst_data3)

message("VST normalization complete!")
message(paste("VST matrix dimensions:",
              nrow(vst_matrix3), "genes x",
              ncol(vst_matrix3), "samples"))

# ── STEP 3: PCA calculation ───────────────────────────────────
message("\nCalculating PCA...")

pca_result3 <- prcomp(t(vst_matrix3),
                      scale. = FALSE)

pca_var3     <- pca_result3$sdev^2
pca_var_pct3 <- round(pca_var3 / sum(pca_var3) * 100, 1)

message("Variance explained:")
message(paste("PC1:", pca_var_pct3[1], "%"))
message(paste("PC2:", pca_var_pct3[2], "%"))
message(paste("PC3:", pca_var_pct3[3], "%"))
message(paste("PC4:", pca_var_pct3[4], "%"))

# ── STEP 4: Prepare PCA dataframe ──────────────────────────────
pca_df3 <- data.frame(
  PC1       = pca_result3$x[, 1],
  PC2       = pca_result3$x[, 2],
  PC3       = pca_result3$x[, 3],
  PC4       = pca_result3$x[, 4],
  Condition = tcga_metadata_clean$Condition,
  Site      = tcga_metadata_clean$Primary_Site_Group,
  Barcode   = tcga_metadata_clean$barcode
)

# ── STEP 5: Plot 1 — PCA by Condition ─────────────────────────
p1 <- ggplot(pca_df3,
             aes(x     = PC1,
                 y     = PC2,
                 color = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  stat_ellipse(aes(group = Condition),
               level     = 0.95,
               linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#2196F3",
                                "Tumor"  = "#F44336")) +
  labs(
    title    = "PCA — Custom Filtered Genes",
    subtitle = paste0(nrow(tcga_counts_custom),
                      " genes (Both+Normal+Tumor specific)"),
    x        = paste0("PC1 (", pca_var_pct3[1], "% variance)"),
    y        = paste0("PC2 (", pca_var_pct3[2], "% variance)"),
    color    = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

# ── STEP 6: Plot 2 — PCA by Site ──────────────────────────────
site_colors <- c(
  "Tongue"                = "#E91E63",
  "Floor_of_Mouth"        = "#9C27B0",
  "Gum"                   = "#3F51B5",
  "Lip"                   = "#2196F3",
  "Cheek_Mucosa"          = "#009688",
  "Palate"                = "#FF9800",
  "Mouth_NOS"             = "#795548",
  "Other_and_ill_defined" = "#607D8B"
)

p2 <- ggplot(pca_df3,
             aes(x     = PC1,
                 y     = PC2,
                 color = Site,
                 shape = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  scale_color_manual(values = site_colors) +
  scale_shape_manual(values = c("Normal" = 17,
                                "Tumor"  = 16)) +
  labs(
    title    = "PCA — Colored by Site",
    subtitle = "Custom filtered genes",
    x        = paste0("PC1 (", pca_var_pct3[1], "% variance)"),
    y        = paste0("PC2 (", pca_var_pct3[2], "% variance)"),
    color    = "Site",
    shape    = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size  = 11,
                                   hjust = 0.5,
                                   color = "gray40"),
    legend.position = "right"
  )

# ── STEP 7: Plot 3 — PC1 vs PC3 ───────────────────────────────
p3 <- ggplot(pca_df3,
             aes(x     = PC1,
                 y     = PC3,
                 color = Condition)) +
  geom_point(size  = 2.5,
             alpha = 0.8) +
  stat_ellipse(aes(group = Condition),
               level     = 0.95,
               linewidth = 0.8) +
  scale_color_manual(values = c("Normal" = "#2196F3",
                                "Tumor"  = "#F44336")) +
  labs(
    title = "PCA — PC1 vs PC3",
    x     = paste0("PC1 (", pca_var_pct3[1], "% variance)"),
    y     = paste0("PC3 (", pca_var_pct3[3], "% variance)"),
    color = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size  = 14,
                                   face  = "bold",
                                   hjust = 0.5),
    legend.position = "right"
  )

# ── STEP 8: Plot 4 — Scree plot ───────────────────────────────
scree_df3 <- data.frame(
  PC       = factor(paste0("PC", 1:10),
                    levels = paste0("PC", 1:10)),
  Variance = pca_var_pct3[1:10]
)

p4 <- ggplot(scree_df3,
             aes(x = PC, y = Variance)) +
  geom_bar(stat  = "identity",
           fill  = "#4CAF50",
           width = 0.6) +
  geom_line(aes(group = 1),
            color     = "red",
            linewidth = 0.8) +
  geom_point(color = "red", size = 3) +
  geom_text(aes(label = paste0(Variance, "%")),
            vjust    = -0.5,
            size     = 3.5,
            fontface = "bold") +
  labs(
    title    = "Scree Plot — Custom Filtered Genes",
    x        = "Principal Component",
    y        = "Variance Explained (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size  = 14,
                              face  = "bold",
                              hjust = 0.5)
  )

# ── STEP 9: Combine all plots ─────────────────────────────────
combined_plot3 <- grid.arrange(
  p1, p2, p3, p4,
  ncol = 2,
  nrow = 2,
  top  = grid::textGrob(
    "TCGA HNSC — PCA with Custom Filtered Genes (15,391)",
    gp = grid::gpar(fontsize = 16,
                    fontface = "bold")
  )
)

# ── STEP 10: Save plot ────────────────────────────────────────
ggsave(
  "QC_PCA_Custom_Filtered_TCGA.png",
  plot   = combined_plot3,
  width  = 16,
  height = 14,
  dpi    = 300,
  bg     = "white"
)

message("Plot saved: QC_PCA_Custom_Filtered_TCGA.png")

# ── STEP 11: Compare with previous filtering ──────────────────
message("\n=== COMPARISON ===")
message("Previous (filterByExpr, 16,708 genes):")
message("→ PC1 = 13.8%, PC2 = 9.1%")
message("\nNew (Custom filtering, 15,391 genes):")
message(paste("→ PC1 =", pca_var_pct3[1],
              "%, PC2 =", pca_var_pct3[2], "%"))

message("\nReady for Step 1.4 — Correlation Heatmap with custom data!")



# ══════════════════════════════════════════════════════════════
# STEP 1.4 — SAMPLE CORRELATION HEATMAP (Custom Filtered Data)
# ══════════════════════════════════════════════════════════════

library(pheatmap)
library(RColorBrewer)

message("Creating Sample Correlation Heatmap...")
message(paste("Using VST matrix:",
              nrow(vst_matrix3), "genes x",
              ncol(vst_matrix3), "samples"))

# ── Calculate sample correlations ─────────────────────────────
message("\nCalculating Pearson correlations...")

sample_cors3 <- cor(vst_matrix3, method = "pearson")

message(paste("Correlation matrix dimensions:",
              nrow(sample_cors3), "x",
              ncol(sample_cors3)))

# ── Check correlation values ──────────────────────────────────
message("\nCorrelation summary:")
message(paste("Min correlation :",
              round(min(sample_cors3), 4)))
message(paste("Max correlation :",
              round(max(sample_cors3), 4)))
message(paste("Mean correlation:",
              round(mean(sample_cors3), 4)))

# ── Prepare annotation ─────────────────────────────────────────
annotation_col3 <- data.frame(
  Condition = tcga_metadata_clean$Condition,
  Site      = tcga_metadata_clean$Primary_Site_Group,
  row.names = colnames(vst_matrix3)
)

ann_colors3 <- list(
  Condition = c(
    "Normal" = "#2196F3",
    "Tumor"  = "#F44336"
  ),
  Site = c(
    "Tongue"                = "#E91E63",
    "Floor_of_Mouth"        = "#9C27B0",
    "Gum"                   = "#3F51B5",
    "Lip"                   = "#2196F3",
    "Cheek_Mucosa"          = "#009688",
    "Palate"                = "#FF9800",
    "Mouth_NOS"             = "#795548",
    "Other_and_ill_defined" = "#607D8B"
  )
)

# ── Plot heatmap ──────────────────────────────────────────────
message("Plotting correlation heatmap...")

png("QC_Correlation_Heatmap_Custom_TCGA.png",
    width  = 14,
    height = 12,
    units  = "in",
    res    = 300,
    bg     = "white")

pheatmap(
  sample_cors3,
  annotation_col    = annotation_col3,
  annotation_row    = annotation_col3,
  annotation_colors = ann_colors3,
  color             = colorRampPalette(
    rev(brewer.pal(9, "RdYlBu")))(100),
  show_rownames     = FALSE,
  show_colnames     = FALSE,
  clustering_method = "ward.D2",
  main              = "Sample Correlation Heatmap — Custom Filtered (15,391 genes)",
  fontsize          = 10,
  border_color      = NA
)

dev.off()
message("Plot saved: QC_Correlation_Heatmap_Custom_TCGA.png")

# ── Within group correlations ─────────────────────────────────
message("\n=== CORRELATION ANALYSIS ===")

normal_samples3 <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Normal"]
tumor_samples3 <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Tumor"]

# Normal vs Normal
normal_cors3 <- sample_cors3[normal_samples3, normal_samples3]
diag(normal_cors3) <- NA
message(paste("Normal vs Normal mean correlation:",
              round(mean(normal_cors3, na.rm = TRUE), 4)))

# Tumor vs Tumor
tumor_cors3 <- sample_cors3[tumor_samples3, tumor_samples3]
diag(tumor_cors3) <- NA
message(paste("Tumor vs Tumor mean correlation:",
              round(mean(tumor_cors3, na.rm = TRUE), 4)))

# Normal vs Tumor
normal_tumor_cors3 <- sample_cors3[normal_samples3, tumor_samples3]
message(paste("Normal vs Tumor mean correlation:",
              round(mean(normal_tumor_cors3, na.rm = TRUE), 4)))

# ── Find low correlation samples ──────────────────────────────
message("\n=== LOW CORRELATION SAMPLES ===")

mean_sample_cors3 <- rowMeans(sample_cors3)
low_cor_threshold  <- 0.85
low_cor_samples3   <- names(mean_sample_cors3[
  mean_sample_cors3 < low_cor_threshold])

message(paste("Samples with mean correlation < 0.85:",
              length(low_cor_samples3)))

if (length(low_cor_samples3) > 0) {
  low_cor_df3 <- data.frame(
    Barcode   = low_cor_samples3,
    Mean_Cor  = round(mean_sample_cors3[low_cor_samples3], 4),
    Condition = tcga_metadata_clean$Condition[
      tcga_metadata_clean$barcode %in% low_cor_samples3],
    Site      = tcga_metadata_clean$Primary_Site_Group[
      tcga_metadata_clean$barcode %in% low_cor_samples3]
  )
  low_cor_df3 <- low_cor_df3[order(low_cor_df3$Mean_Cor), ]
  print(low_cor_df3)
} else {
  message("All samples have good correlation ✅")
}

# ── Summary ───────────────────────────────────────────────────
message("\n=== CORRELATION HEATMAP SUMMARY (Custom Filtered) ===")
message(paste("Total samples      :", ncol(vst_matrix3)))
message(paste("Total genes        :", nrow(vst_matrix3)))
message(paste("Normal-Normal cor  :",
              round(mean(normal_cors3, na.rm = TRUE), 4)))
message(paste("Tumor-Tumor cor    :",
              round(mean(tumor_cors3, na.rm = TRUE), 4)))
message(paste("Normal-Tumor cor   :",
              round(mean(normal_tumor_cors3, na.rm = TRUE), 4)))
message(paste("Low cor samples    :", length(low_cor_samples3)))

# ── Compare with previous filtering ───────────────────────────
message("\n=== COMPARISON WITH PREVIOUS (filterByExpr) ===")
message("Previous (16,708 genes):")
message("→ Normal-Normal: 0.8601")
message("→ Tumor-Tumor  : 0.8976")
message("→ Normal-Tumor : 0.8414")
message("→ Low cor samples: 25")

message("\nNew (Custom filtered, 15,391 genes):")
message(paste("→ Normal-Normal:",
              round(mean(normal_cors3, na.rm = TRUE), 4)))
message(paste("→ Tumor-Tumor  :",
              round(mean(tumor_cors3, na.rm = TRUE), 4)))
message(paste("→ Normal-Tumor :",
              round(mean(normal_tumor_cors3, na.rm = TRUE), 4)))
message(paste("→ Low cor samples:", length(low_cor_samples3)))


# ── Regenerate heatmap with explicit error handling ────────────
message("Regenerating correlation heatmap...")

# Close any open graphics devices first
while (dev.cur() != 1) dev.off()

# Try again with explicit settings
tryCatch({
  png("QC_Correlation_Heatmap_Custom_TCGA_v2.png",
      width  = 3000,
      height = 2500,
      res    = 300,
      bg     = "white")
  
  pheatmap(
    sample_cors3,
    annotation_col    = annotation_col3,
    annotation_row    = annotation_col3,
    annotation_colors = ann_colors3,
    color             = colorRampPalette(
      rev(brewer.pal(9, "RdYlBu")))(100),
    show_rownames     = FALSE,
    show_colnames     = FALSE,
    clustering_method = "ward.D2",
    main              = "Sample Correlation — Custom Filtered (15,391 genes)",
    fontsize          = 10,
    border_color      = NA
  )
  
  dev.off()
  message("Plot saved successfully: QC_Correlation_Heatmap_Custom_TCGA_v2.png")
}, error = function(e) {
  dev.off()
  message(paste("Error occurred:", e$message))
})

# Verify file exists and has reasonable size
file_info <- file.info("QC_Correlation_Heatmap_Custom_TCGA_v2.png")
message(paste("File size:", file_info$size, "bytes"))









# ══════════════════════════════════════════════════════════════
# CORRELATION HEATMAP — filterByExpr Data (16,708 genes)
# ══════════════════════════════════════════════════════════════

library(pheatmap)
library(RColorBrewer)

message("Creating Correlation Heatmap for filterByExpr data...")
message(paste("Using VST matrix:",
              nrow(vst_matrix2), "genes x",
              ncol(vst_matrix2), "samples"))

# ── Close any open graphics devices ────────────────────────────
while (dev.cur() != 1) dev.off()

# ── Calculate sample correlations ─────────────────────────────
message("\nCalculating Pearson correlations...")

sample_cors2 <- cor(vst_matrix2, method = "pearson")

message(paste("Correlation matrix dimensions:",
              nrow(sample_cors2), "x",
              ncol(sample_cors2)))

# ── Prepare annotation ──────────────────────────────────────────
annotation_col2 <- data.frame(
  Condition = tcga_metadata_clean$Condition,
  Site      = tcga_metadata_clean$Primary_Site_Group,
  row.names = colnames(vst_matrix2)
)

ann_colors2 <- list(
  Condition = c(
    "Normal" = "#2196F3",
    "Tumor"  = "#F44336"
  ),
  Site = c(
    "Tongue"                = "#E91E63",
    "Floor_of_Mouth"        = "#9C27B0",
    "Gum"                   = "#3F51B5",
    "Lip"                   = "#2196F3",
    "Cheek_Mucosa"          = "#009688",
    "Palate"                = "#FF9800",
    "Mouth_NOS"             = "#795548",
    "Other_and_ill_defined" = "#607D8B"
  )
)

# ── Plot and save heatmap ──────────────────────────────────────
message("Plotting correlation heatmap...")

tryCatch({
  png("QC_Correlation_Heatmap_filterByExpr_TCGA.png",
      width  = 3000,
      height = 2500,
      res    = 300,
      bg     = "white")
  
  pheatmap(
    sample_cors2,
    annotation_col    = annotation_col2,
    annotation_row    = annotation_col2,
    annotation_colors = ann_colors2,
    color             = colorRampPalette(
      rev(brewer.pal(9, "RdYlBu")))(100),
    show_rownames     = FALSE,
    show_colnames     = FALSE,
    clustering_method = "ward.D2",
    main              = "Sample Correlation — filterByExpr (16,708 genes)",
    fontsize          = 10,
    border_color      = NA
  )
  
  dev.off()
  message("Plot saved successfully!")
}, error = function(e) {
  dev.off()
  message(paste("Error:", e$message))
})

# Verify file
file_info <- file.info("QC_Correlation_Heatmap_filterByExpr_TCGA.png")
message(paste("\nFile size:", file_info$size, "bytes"))

# ── Within group correlations (already calculated, recompute for clarity) ──
message("\n=== CORRELATION SUMMARY (filterByExpr, 16,708 genes) ===")

normal_samples2 <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Normal"]
tumor_samples2 <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$Condition == "Tumor"]

normal_cors2 <- sample_cors2[normal_samples2, normal_samples2]
diag(normal_cors2) <- NA

tumor_cors2 <- sample_cors2[tumor_samples2, tumor_samples2]
diag(tumor_cors2) <- NA

normal_tumor_cors2 <- sample_cors2[normal_samples2, tumor_samples2]

message(paste("Normal-Normal cor :",
              round(mean(normal_cors2, na.rm = TRUE), 4)))
message(paste("Tumor-Tumor cor   :",
              round(mean(tumor_cors2, na.rm = TRUE), 4)))
message(paste("Normal-Tumor cor  :",
              round(mean(normal_tumor_cors2, na.rm = TRUE), 4)))

# ── Final comparison table ────────────────────────────────────
message("\n=== SIDE-BY-SIDE COMPARISON ===")
comparison_df <- data.frame(
  Metric = c("Genes", "Normal-Normal", "Tumor-Tumor",
             "Normal-Tumor", "Low_cor_samples"),
  filterByExpr = c(16708, 0.8601, 0.8976, 0.8414, 25),
  Custom_Filter = c(15391, 0.8330, 0.8786, 0.8100, 62)
)
print(comparison_df)

message("\nfilterByExpr performs BETTER on all correlation metrics ")

message("\nReady for next step!")


message("Checking sample_type values...")
print(table(tcga_metadata_clean$sample_type, useNA = "ifany"))

# Find metastatic sample details
metastatic_sample <- tcga_metadata_clean %>%
  filter(sample_type == "Metastatic")

message("\nMetastatic sample details:")
print(metastatic_sample[, c("barcode",
                            "Condition",
                            "Primary_Site_Group",
                            "tissue_or_organ_of_origin",
                            "sample_type")])



setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/see this")

# ══════════════════════════════════════════════════════════════
# CSV OF GENES REMOVED BY CUSTOM FILTERING (4,087 genes)
# ══════════════════════════════════════════════════════════════

message("Creating CSV for custom filtering removed genes...")

# ── Identify removed genes from custom filtering ───────────────
# These are genes where remove_gene == TRUE
removed_gene_ids_custom <- gene_summary_final$Gene[
  gene_summary_final$Category == "Removed"]

message(paste("Total genes removed by custom filtering:",
              length(removed_gene_ids_custom)))

# ── Get raw counts for these removed genes ────────────────────
removed_genes_counts_custom <- tcga_counts_filtered[
  removed_gene_ids_custom, ]

message(paste("Removed genes count matrix:",
              nrow(removed_genes_counts_custom), "genes x",
              ncol(removed_genes_counts_custom), "samples"))

# ── Gene level summary (with Normal/Tumor percentages) ─────────
removed_genes_summary_custom <- gene_summary_final %>%
  dplyr::filter(Category == "Removed") %>%
  dplyr::select(Gene,
                Normal_pct_above10,
                Tumor_pct_above10,
                Normal_above10,
                Tumor_above10,
                Normal_below10,
                Tumor_below10) %>%
  dplyr::mutate(
    Total_Counts = rowSums(removed_genes_counts_custom),
    Mean_Counts  = round(rowMeans(removed_genes_counts_custom), 2),
    Max_Counts   = apply(removed_genes_counts_custom, 1, max)
  )

removed_genes_summary_custom <- removed_genes_summary_custom[
  order(removed_genes_summary_custom$Total_Counts,
        decreasing = TRUE), ]

message("\nTop 10 removed genes (custom filtering):")
print(head(removed_genes_summary_custom, 10))

# ── Save gene-level summary ─────────────────────────────────────
write.csv(
  removed_genes_summary_custom,
  "Custom_Filtering_Removed_Genes_Summary.csv",
  row.names = FALSE
)
message("\nSaved: Custom_Filtering_Removed_Genes_Summary.csv")

# ── Save Full Raw Counts Matrix ─────────────────────────────────
write.csv(
  removed_genes_counts_custom,
  "Custom_Filtering_Removed_Genes_Raw_Counts.csv",
  row.names = TRUE
)
message("Saved: Custom_Filtering_Removed_Genes_Raw_Counts.csv")

# ── Save Metadata ────────────────────────────────────────────────
metadata_for_removed_custom <- tcga_metadata_clean %>%
  dplyr::select(barcode, Condition, Site_Label,
         Primary_Site_Group,
         tissue_or_organ_of_origin,
         primary_site,
         sample_type)

write.csv(
  metadata_for_removed_custom,
  "Custom_Filtering_Removed_Genes_Sample_Metadata.csv",
  row.names = FALSE
)
message("Saved: Custom_Filtering_Removed_Genes_Sample_Metadata.csv")

# ── Combined long format (Gene + Sample + Count + Metadata) ────
message("\nCreating combined long-format file...")

removed_genes_long_custom <- removed_genes_counts_custom %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  pivot_longer(
    cols      = -Gene,
    names_to  = "barcode",
    values_to = "Raw_Count"
  )

removed_genes_long_meta_custom <- removed_genes_long_custom %>%
  left_join(metadata_for_removed_custom, by = "barcode")

write.csv(
  removed_genes_long_meta_custom,
  "Custom_Filtering_Removed_Genes_With_Metadata_Long.csv",
  row.names = FALSE
)
message("Saved: Custom_Filtering_Removed_Genes_With_Metadata_Long.csv")

# ── Final summary ───────────────────────────────────────────────
message("\n=== ALL FILES SAVED (Custom Filtering Removed Genes) ===")
message(paste("Total genes removed:", length(removed_gene_ids_custom)))
message(paste("Total samples      :", ncol(removed_genes_counts_custom)))
message("\nFiles created:")
message("  1. Custom_Filtering_Removed_Genes_Summary.csv")
message("     → Gene stats + Normal/Tumor % above 10")
message("  2. Custom_Filtering_Removed_Genes_Raw_Counts.csv")
message("     → Full gene x sample raw count matrix")
message("  3. Custom_Filtering_Removed_Genes_Sample_Metadata.csv")
message("     → Sample metadata")
message("  4. Custom_Filtering_Removed_Genes_With_Metadata_Long.csv")
message("     → Combined long format (most useful for analysis)")





# ══════════════════════════════════════════════════════════════
# SITE-WISE RAW COUNTS + METADATA — Custom Filtered Genes (15,391)
# ══════════════════════════════════════════════════════════════

message("Creating site-wise files using Custom Filtered genes...")

# ── Output directory ────────────────────────────────────────────
output_dir_custom <- "OSCC_Custom_Filtered_Matrices"
if (!dir.exists(output_dir_custom)) dir.create(output_dir_custom)

# ── Metadata columns to save ────────────────────────────────────
meta_cols <- c("barcode", "Condition", "Site_Label",
               "Primary_Site_Group",
               "tissue_or_organ_of_origin",
               "sample_type")

# Keep only columns that exist
meta_cols <- meta_cols[meta_cols %in% colnames(tcga_metadata_clean)]

# ── STEP 1: Save ALL SITES combined ──────────────────────────────
message("\nSaving ALL_SITES combined files...")

write.csv(
  tcga_counts_custom,
  file.path(output_dir_custom, "ALL_SITES_Raw_Counts.csv"),
  row.names = TRUE
)

write.csv(
  tcga_metadata_clean %>% dplyr::select(dplyr::all_of(meta_cols)),
  file.path(output_dir_custom, "ALL_SITES_Metadata.csv"),
  row.names = FALSE
)
message("Saved: ALL_SITES combined (Custom filtered, 15,391 genes)")

# ── STEP 2: Save per site files ──────────────────────────────────
unique_sites <- sort(unique(tcga_metadata_clean$Primary_Site_Group))
unique_sites <- unique_sites[!is.na(unique_sites) & unique_sites != ""]

for (site in unique_sites) {
  
  site_meta <- tcga_metadata_clean %>%
    dplyr::filter(Primary_Site_Group == site)
  
  n_tumor  <- sum(site_meta$Condition == "Tumor",  na.rm = TRUE)
  n_normal <- sum(site_meta$Condition == "Normal", na.rm = TRUE)
  
  if (nrow(site_meta) < 1) {
    message(paste("Skipping:", site, "— 0 samples"))
    next
  }
  
  if (n_normal == 0) {
    message(paste("Note:", site, "— no normal samples"))
  }
  
  # Count matrix for this site (using custom filtered genes)
  site_counts <- tcga_counts_custom[, site_meta$barcode, drop = FALSE]
  
  # Clean filename
  clean_name <- gsub("[^[:alnum:] ]", "", site)
  clean_name <- gsub("\\s+", "_", trimws(clean_name))
  clean_name <- gsub("__+", "_", clean_name)
  
  # Save count matrix
  write.csv(
    site_counts,
    file.path(output_dir_custom,
              paste0(clean_name, "_Raw_Counts.csv")),
    row.names = TRUE
  )
  
  # Save metadata
  write.csv(
    site_meta %>% dplyr::select(dplyr::all_of(meta_cols)),
    file.path(output_dir_custom,
              paste0(clean_name, "_Metadata.csv")),
    row.names = FALSE
  )
  
  message(paste0("Saved: ", site,
                 "  (Tumor=", n_tumor,
                 ", Normal=", n_normal,
                 ", Total=", nrow(site_meta), ")"))
}

# ── Final summary ─────────────────────────────────────────────────
message("\n=== ALL DONE ===")
message(paste("Files saved in:", output_dir_custom))
message(paste("Total genes (custom filtered):",
              nrow(tcga_counts_custom)))
message("\nFinal summary:")
print(table(tcga_metadata_clean$Primary_Site_Group,
            tcga_metadata_clean$Condition))





# ══════════════════════════════════════════════════════════════
# REMOVE METASTATIC SAMPLE FROM CUSTOM FILTERED DATA
# AND CREATE NEW SITE-WISE FILES (without metastatic)
# ══════════════════════════════════════════════════════════════

message("Removing metastatic sample from custom filtered dataset...")

# ── STEP 1: Identify metastatic sample ─────────────────────────
message("\nChecking sample_type values...")
print(table(tcga_metadata_clean$sample_type, useNA = "ifany"))

metastatic_barcode <- tcga_metadata_clean$barcode[
  tcga_metadata_clean$sample_type == "Metastatic"]

message(paste("\nMetastatic sample barcode:", metastatic_barcode))

metastatic_sample_meta <- tcga_metadata_clean %>%
  dplyr::filter(sample_type == "Metastatic")

message("\nMetastatic sample details:")
print(metastatic_sample_meta[, c("barcode", "Condition",
                                 "Primary_Site_Group",
                                 "tissue_or_organ_of_origin",
                                 "sample_type")])

# ── STEP 2: Save metastatic sample SEPARATELY ──────────────────
output_dir_meta <- "Metastatic_Sample_Removed"
if (!dir.exists(output_dir_meta)) dir.create(output_dir_meta)

# Save metastatic sample counts (custom filtered genes)
metastatic_counts <- tcga_counts_custom[, metastatic_barcode, drop = FALSE]

write.csv(
  metastatic_counts,
  file.path(output_dir_meta, "Metastatic_Sample_Raw_Counts.csv"),
  row.names = TRUE
)
message(paste("\nSaved metastatic sample counts:",
              nrow(metastatic_counts), "genes x",
              ncol(metastatic_counts), "sample"))

# Save metastatic sample metadata
write.csv(
  metastatic_sample_meta,
  file.path(output_dir_meta, "Metastatic_Sample_Metadata.csv"),
  row.names = FALSE
)
message("Saved metastatic sample metadata")

# ── STEP 3: Remove metastatic sample from main dataset ──────────
message("\nRemoving metastatic sample from main dataset...")

message(paste("Before removal:", ncol(tcga_counts_custom), "samples"))


tcga_counts_custom_clean <- tcga_counts_custom[,
                                               !colnames(tcga_counts_custom) %in% metastatic_barcode]

tcga_metadata_clean_v2 <- tcga_metadata_clean %>%
  dplyr::filter(sample_type != "Metastatic")

message(paste("After removal :", ncol(tcga_counts_custom_clean), "samples"))
message(paste("Samples removed:",
              ncol(tcga_counts_custom) - ncol(tcga_counts_custom_clean)))

# Verify
message(paste("\nValidation:",
              all(colnames(tcga_counts_custom_clean) ==
                    tcga_metadata_clean_v2$barcode)))

message("\nCondition breakdown after removal:")
print(table(tcga_metadata_clean_v2$Condition))

message("\nSample_type breakdown after removal:")
print(table(tcga_metadata_clean_v2$sample_type))

# ── STEP 4: Create new output directory ──────────────────────────
output_dir_v2 <- "OSCC_Custom_Filtered_Matrices_NoMetastatic"
if (!dir.exists(output_dir_v2)) dir.create(output_dir_v2)

meta_cols <- c("barcode", "Condition", "Site_Label",
               "Primary_Site_Group",
               "tissue_or_organ_of_origin",
               "primary_site",
               "sample_type")
meta_cols <- meta_cols[meta_cols %in% colnames(tcga_metadata_clean_v2)]

# ── STEP 5: Save ALL SITES combined (without metastatic) ────────
write.csv(
  tcga_counts_custom_clean,
  file.path(output_dir_v2, "ALL_SITES_Raw_Counts.csv"),
  row.names = TRUE
)

write.csv(
  tcga_metadata_clean_v2 %>% dplyr::select(dplyr::all_of(meta_cols)),
  file.path(output_dir_v2, "ALL_SITES_Metadata.csv"),
  row.names = FALSE
)
message("\nSaved: ALL_SITES combined (without metastatic)")

# ── STEP 6: Save per site files (without metastatic) ─────────────
unique_sites <- sort(unique(tcga_metadata_clean_v2$Primary_Site_Group))
unique_sites <- unique_sites[!is.na(unique_sites) & unique_sites != ""]

for (site in unique_sites) {
  
  site_meta <- tcga_metadata_clean_v2 %>%
    dplyr::filter(Primary_Site_Group == site)
  
  n_tumor  <- sum(site_meta$Condition == "Tumor",  na.rm = TRUE)
  n_normal <- sum(site_meta$Condition == "Normal", na.rm = TRUE)
  
  if (nrow(site_meta) < 1) {
    message(paste("Skipping:", site, "— 0 samples"))
    next
  }
  
  if (n_normal == 0) {
    message(paste("Note:", site, "— no normal samples"))
  }
  
  site_counts <- tcga_counts_custom_clean[, site_meta$barcode, drop = FALSE]
  
  clean_name <- gsub("[^[:alnum:] ]", "", site)
  clean_name <- gsub("\\s+", "_", trimws(clean_name))
  clean_name <- gsub("__+", "_", clean_name)
  
  write.csv(
    site_counts,
    file.path(output_dir_v2, paste0(clean_name, "_Raw_Counts.csv")),
    row.names = TRUE
  )
  
  write.csv(
    site_meta %>% dplyr::select(dplyr::all_of(meta_cols)),
    file.path(output_dir_v2, paste0(clean_name, "_Metadata.csv")),
    row.names = FALSE
  )
  
  message(paste0("Saved: ", site,
                 "  (Tumor=", n_tumor,
                 ", Normal=", n_normal,
                 ", Total=", nrow(site_meta), ")"))
}

# ── Final summary ─────────────────────────────────────────────────
message("\n=== ALL DONE ===")
message(paste("Metastatic sample saved separately in:", output_dir_meta))
message(paste("Clean dataset (no metastatic) saved in:", output_dir_v2))
message(paste("Total genes:", nrow(tcga_counts_custom_clean)))
message(paste("Total samples:", ncol(tcga_counts_custom_clean)))
message("\nFinal site summary (without metastatic):")
print(table(tcga_metadata_clean_v2$Primary_Site_Group,
            tcga_metadata_clean_v2$Condition))




# ══════════════════════════════════════════════════════════════
# CHECK GAPDH EXPRESSION PATTERN — TONGUE SITE (Normal vs Tumor)
# ══════════════════════════════════════════════════════════════
setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")
message("Checking GAPDH gene expression in Tongue site...")

# ── STEP 1: Find GAPDH Ensembl ID ──────────────────────────────
# GAPDH Ensembl ID is: ENSG00000111640

gapdh_id <- "ENSG00000111640"

message(paste("GAPDH Ensembl ID:", gapdh_id))

# Check if GAPDH is present in our filtered data
if (gapdh_id %in% rownames(tcga_counts_custom_clean)) {
  message("GAPDH found in filtered dataset ✅")
} else {
  message("GAPDH NOT found in filtered dataset — checking original data")
  if (gapdh_id %in% rownames(tcga_counts_filtered)) {
    message("GAPDH found in pre-filtering data")
  } else {
    message("GAPDH not found anywhere — check gene ID")
  }
}

# ── STEP 2: Get Tongue site samples ────────────────────────────
tongue_meta <- tcga_metadata_clean_v2 %>%
  dplyr::filter(Primary_Site_Group == "Tongue")

message(paste("\nTongue samples:", nrow(tongue_meta)))
message("Condition breakdown:")
print(table(tongue_meta$Condition))

# ── STEP 3: Extract GAPDH counts for Tongue samples ────────────
gapdh_counts_tongue <- tcga_counts_custom_clean[gapdh_id,
                                                tongue_meta$barcode]

# ── STEP 4: Create dataframe for analysis ──────────────────────
gapdh_df <- data.frame(
  Barcode    = tongue_meta$barcode,
  Condition  = tongue_meta$Condition,
  GAPDH_Count = as.numeric(gapdh_counts_tongue)
)

message("\nGAPDH raw counts in Tongue samples:")
print(gapdh_df)

# ── STEP 5: Summary statistics ──────────────────────────────────
message("\n=== GAPDH EXPRESSION SUMMARY (Tongue) ===")

gapdh_summary <- gapdh_df %>%
  dplyr::group_by(Condition) %>%
  dplyr::summarise(
    N         = dplyr::n(),
    Mean      = round(mean(GAPDH_Count), 2),
    Median    = median(GAPDH_Count),
    SD        = round(sd(GAPDH_Count), 2),
    Min       = min(GAPDH_Count),
    Max       = max(GAPDH_Count)
  )

print(gapdh_summary)

# ── STEP 6: Statistical test (Wilcoxon) ─────────────────────────
wilcox_result <- wilcox.test(
  GAPDH_Count ~ Condition,
  data = gapdh_df
)

message("\nWilcoxon test result:")
print(wilcox_result)

# ── STEP 7: Plot — Boxplot + Jitter ──────────────────────────────
library(ggplot2)

p_gapdh <- ggplot(gapdh_df,
                  aes(x = Condition, y = GAPDH_Count,
                      fill = Condition)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = Condition),
              width = 0.2, size = 2.5, alpha = 0.8) +
  scale_fill_manual(values = c("Normal" = "#2196F3",
                               "Tumor"  = "#F44336")) +
  scale_color_manual(values = c("Normal" = "#1565C0",
                                "Tumor"  = "#B71C1C")) +
  labs(
    title    = "GAPDH Expression — Tongue Site",
    subtitle = paste0("Wilcoxon p-value = ",
                      signif(wilcox_result$p.value, 4)),
    x        = "Condition",
    y        = "Raw Count"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title      = element_text(size = 14, face = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size = 11, hjust = 0.5,
                                   color = "gray40"),
    legend.position = "none"
  )

ggsave(
  "GAPDH_Expression_Tongue.png",
  plot   = p_gapdh,
  width  = 8,
  height = 7,
  dpi    = 300,
  bg     = "white"
)

message("\nPlot saved: GAPDH_Expression_Tongue.png")

# ── STEP 8: Save CSV ──────────────────────────────────────────────
write.csv(
  gapdh_df,
  "GAPDH_Expression_Tongue_RawData.csv",
  row.names = FALSE
)
message("Saved: GAPDH_Expression_Tongue_RawData.csv")

message("\n=== DONE ===")

setwd("C:/Users/sanjay parihar/OneDrive/Documents/SRIP_internship_project/Raw_count_matrix")
# ══════════════════════════════════════════════════════════════
# STEP 1: ADD SAMPLE ALIAS TO METADATA (Normal_1, Tumor_1, etc.)
# ══════════════════════════════════════════════════════════════

message("Adding sample alias to ALL_SITES_Metadata...")

# ── Load the metadata file ──────────────────────────────────────
all_sites_meta <- read.csv(
  "OSCC_Custom_Filtered_Matrices/ALL_SITES_Metadata.csv",
  check.names = FALSE
)

message(paste("Total samples:", nrow(all_sites_meta)))
message("\nCondition breakdown:")
print(table(all_sites_meta$Condition))

# ── Create Sample_Alias column ────────────────────────────────
# Order: Keep original order, but number within each Condition group

all_sites_meta <- all_sites_meta %>%
  dplyr::group_by(Condition) %>%
  dplyr::mutate(
    Sample_Alias = paste0(Condition, "_", dplyr::row_number())
  ) %>%
  dplyr::ungroup()

message("\nFirst 10 rows with alias:")
print(all_sites_meta[1:10, c("barcode", "Condition", "Sample_Alias")])

message("\nLast 10 rows with alias:")
print(tail(all_sites_meta[, c("barcode", "Condition", "Sample_Alias")], 10))

# Verify count of aliases matches condition counts
message("\nAlias count verification:")
print(table(all_sites_meta$Condition))
message(paste("Total Normal aliases  :",
              sum(grepl("^Normal_", all_sites_meta$Sample_Alias))))
message(paste("Total Tumor aliases   :",
              sum(grepl("^Tumor_", all_sites_meta$Sample_Alias))))

# ── Save updated metadata ─────────────────────────────────────
write.csv(
  all_sites_meta,
  "OSCC_Custom_Filtered_Matrices/ALL_SITES_Metadata.csv",
  row.names = FALSE
)
message("\nUpdated ALL_SITES_Metadata.csv saved with Sample_Alias column!")

# ── Also update per-site metadata files with alias ───────────────
message("\nUpdating per-site metadata files...")

site_files <- list.files(
  "OSCC_Custom_Filtered_Matrices",
  pattern = "_Metadata.csv",
  full.names = TRUE
)
site_files <- site_files[!grepl("ALL_SITES", site_files)]

for (f in site_files) {
  site_meta_temp <- read.csv(f, check.names = FALSE)
  
  # Join alias from main metadata (using barcode as key)
  site_meta_temp <- site_meta_temp %>%
    dplyr::left_join(
      all_sites_meta %>% dplyr::select(barcode, Sample_Alias),
      by = "barcode"
    )
  
  write.csv(site_meta_temp, f, row.names = FALSE)
  message(paste("Updated:", basename(f)))
}

message("\n=== ALL METADATA FILES UPDATED WITH SAMPLE ALIAS ===")






# ══════════════════════════════════════════════════════════════
# GAPDH GENE — BAR CHART + DENSITY PLOT (Tongue Site)
# ══════════════════════════════════════════════════════════════

library(ggplot2)
library(gridExtra)

message("Creating GAPDH bar chart and density plot for Tongue site...")

# ── STEP 1: Load Tongue site data ──────────────────────────────
tongue_counts <- read.csv(
  "OSCC_Custom_Filtered_Matrices/Tongue_Raw_Counts.csv",
  row.names = 1, check.names = FALSE
)

tongue_meta <- read.csv(
  "OSCC_Custom_Filtered_Matrices/Tongue_Metadata.csv",
  check.names = FALSE
)

message(paste("Tongue samples:", nrow(tongue_meta)))
print(table(tongue_meta$Condition))

# ── STEP 2: Extract GAPDH expression ────────────────────────────
gapdh_id <- "ENSG00000111640"

gapdh_counts <- as.numeric(tongue_counts[gapdh_id,
                                         tongue_meta$barcode])

# ── STEP 3: Create dataframe with Sample_Alias ──────────────────
gapdh_df <- data.frame(
  Barcode      = tongue_meta$barcode,
  Sample_Alias = tongue_meta$Sample_Alias,
  Condition    = tongue_meta$Condition,
  GAPDH_Count  = gapdh_counts
)

# Order: Normal samples first, then Tumor samples
# Within each group, order by alias number
gapdh_df <- gapdh_df %>%
  dplyr::mutate(
    alias_num = as.numeric(gsub(".*_", "", Sample_Alias))
  ) %>%
  dplyr::arrange(Condition, alias_num)

gapdh_df$Sample_Alias <- factor(gapdh_df$Sample_Alias,
                                levels = gapdh_df$Sample_Alias)

message("\nGAPDH data with Sample_Alias:")
print(gapdh_df[, c("Sample_Alias", "Condition", "GAPDH_Count")])

# ── STEP 4: BAR CHART ────────────────────────────────────────────
p_bar <- ggplot(gapdh_df,
                aes(x = Sample_Alias,
                    y = GAPDH_Count,
                    fill = Condition)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("Normal" = "#2196F3",
                               "Tumor"  = "#F44336")) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title    = "GAPDH Expression — Tongue Site (All Samples)",
    subtitle = "Raw counts per sample",
    x        = "Sample",
    y        = "Raw Count",
    fill     = "Condition"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title      = element_text(size = 14, face = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size = 11, hjust = 0.5,
                                   color = "gray40"),
    axis.text.x     = element_text(angle = 90, hjust = 1,
                                   vjust = 0.5, size = 7),
    legend.position = "top"
  )

ggsave(
  "GAPDH_BarChart_Tongue.png",
  plot   = p_bar,
  width  = 16,
  height = 7,
  dpi    = 300,
  bg     = "white"
)
message("\nSaved: GAPDH_BarChart_Tongue.png")

# ── STEP 5: DENSITY PLOT ──────────────────────────────────────────
p_density <- ggplot(gapdh_df,
                    aes(x = GAPDH_Count, fill = Condition)) +
  geom_density(alpha = 0.5, color = NA) +
  geom_vline(data = gapdh_df %>%
               dplyr::group_by(Condition) %>%
               dplyr::summarise(mean_val = mean(GAPDH_Count)),
             aes(xintercept = mean_val, color = Condition),
             linetype = "dashed", linewidth = 1) +
  scale_fill_manual(values = c("Normal" = "#2196F3",
                               "Tumor"  = "#F44336")) +
  scale_color_manual(values = c("Normal" = "#1565C0",
                                "Tumor"  = "#B71C1C")) +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title    = "GAPDH Expression Density — Tongue Site",
    subtitle = "Dashed lines = group mean",
    x        = "Raw Count",
    y        = "Density",
    fill     = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(size = 14, face = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(size = 11, hjust = 0.5,
                                   color = "gray40"),
    legend.position = "top"
  ) +
  guides(color = "none")

ggsave(
  "GAPDH_DensityPlot_Tongue.png",
  plot   = p_density,
  width  = 9,
  height = 7,
  dpi    = 300,
  bg     = "white"
)
message("Saved: GAPDH_DensityPlot_Tongue.png")

# ── STEP 6: Combine both plots ────────────────────────────────────
combined_gapdh <- grid.arrange(
  p_bar, p_density,
  ncol = 1,
  top  = grid::textGrob(
    "GAPDH Gene Expression Analysis — Tongue Site",
    gp = grid::gpar(fontsize = 16, fontface = "bold")
  )
)

ggsave(
  "GAPDH_Combined_Tongue.png",
  plot   = combined_gapdh,
  width  = 16,
  height = 13,
  dpi    = 300,
  bg     = "white"
)
message("Saved: GAPDH_Combined_Tongue.png")

# ── STEP 7: Summary statistics ────────────────────────────────────
message("\n=== GAPDH SUMMARY STATISTICS (Tongue) ===")
gapdh_summary <- gapdh_df %>%
  dplyr::group_by(Condition) %>%
  dplyr::summarise(
    N      = dplyr::n(),
    Mean   = round(mean(GAPDH_Count), 2),
    Median = median(GAPDH_Count),
    SD     = round(sd(GAPDH_Count), 2),
    Min    = min(GAPDH_Count),
    Max    = max(GAPDH_Count)
  )
print(gapdh_summary)

# ── Save data ──────────────────────────────────────────────────────
write.csv(
  gapdh_df,
  "GAPDH_Tongue_Data_With_Alias.csv",
  row.names = FALSE
)
message("\nSaved: GAPDH_Tongue_Data_With_Alias.csv")

message("\n=== ALL DONE ===")























