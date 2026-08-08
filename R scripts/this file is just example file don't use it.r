#TCGA data 


BiocManager::install("recount3")
BiocManager::install("DESeq2")
BiocManager::install("SummarizedExperiment")



# Set CRAN mirror
options(repos = c(CRAN = "https://cloud.r-project.org"))

# Install BiocManager if not already installed
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Install and load TCGAbiolinks from Bioconductor
BiocManager::install("TCGAbiolinks", update = FALSE)
library(TCGAbiolinks)

# Get all GDC projects
allprojects <- getGDCprojects()

# Filter for TCGA projects
allprojects <- allprojects[grep("TCGA",allprojects$project_id),]
View(allprojects)
# Display the results
print("TCGA Projects available:")
print(allprojects, 20)
print(paste("Total TCGA projects:", nrow(allprojects)))

# Get GTEx data using recount3 (Bioconductor package)
# Install recount3
BiocManager::install("recount3")
library(recount3)
available_data <- available_projects()
gtex_data <- available_data[available_data$file_source == "gtex", ]
print(gtex_data[, c("projects", "oragnism", "file_source")])


BiocManager::install("recount3")    # load TCGA + GTEx data
BiocManager::install("DESeq2")      # differential expression
BiocManager::install("EnhancedVolcano")  # volcano plot
BiocManager::install("ComplexHeatmap")   # heatmap
BiocManager::install("SummarizedExperiment")

# Visualization
install.packages("ggplot2")
install.packages("dplyr")
install.packages("tidyr")
install.packages("pheatmap")    # alternative heatmap
install.packages("RColorBrewer")

cat("All packages installed!\n")

library(recount3)
library(DESeq2)
library(SummarizedExperiment)
library(ggplot2)
library(dplyr)
library(tidyr)

options(timeout = 600)

# Get available projects
all_projects <- available_projects(
  organism     = "human",
  recount3_url = "https://recount-opendata.s3.amazonaws.com/recount3/release"
)

# Filter only TCGA projects
tcga_projects <- subset(all_projects, file_source == "tcga")

# See all TCGA projects
print(tcga_projects$project)

rse_tcga <- create_rse(
  subset(tcga_projects, project == "HNSC"),
  recount3_url = "https://recount-opendata.s3.amazonaws.com/recount3/release"
)

# Convert to read counts
assay(rse_tcga, "counts") <- compute_read_counts(rse_tcga)

cat("TCGA-HNSC loaded!\n")
cat("Total samples:", ncol(rse_tcga), "\n")
cat("Total genes:",   nrow(rse_tcga), "\n")

# See sample metadata
sample_info <- colData(rse_tcga)

# Check what columns are available
print(colnames(sample_info))

# TCGA sample type is in tcga.cgc_sample_sample_type column
# OR in tcga.gdc_cases.samples.sample_type
sample_types <- table(sample_info$tcga.cgc_sample_sample_type)
print(sample_types)

# Extract and display all primary sites available in the data
cat("\n=== PRIMARY SITES ===\n")
primary_sites <- table(sample_info$tcga.gdc_cases.project.primary_site)
print(primary_sites)

# Show unique primary sites only
cat("\nUnique Primary Sites:\n")
unique_sites <- unique(sample_info$tcga.gdc_cases.project.primary_site)
print(unique_sites)
cat("Total unique primary sites:", length(unique_sites), "\n")


# Ensembl IDs for clock genes — universal, always works
clock_ensembl <- c(
  "ENSG00000133794",   # BMAL1 (ARNTL)
  "ENSG00000134852",   # CLOCK
  "ENSG00000179094",   # PER1
  "ENSG00000132326",   # PER2
  "ENSG00000008405",   # CRY1
  "ENSG00000121671",   # CRY2
  "ENSG00000126368",   # NR1D1
  "ENSG00000128274"    # TIMELESS
)

# Clean row names (remove version number like .17)
gene_ids_tcga  <- rownames(rse_tcga)
gene_ids_clean <- sub("\\..*", "", gene_ids_tcga)

# Find matching rows
clock_idx_tcga <- which(gene_ids_clean %in% clock_ensembl)
cat("Clock genes found:", length(clock_idx_tcga), "\n")

# Get counts for only clock genes
clock_counts_tcga <- assay(rse_tcga, "counts")[clock_idx_tcga, ]

# Rename rows with readable gene names
ensembl_to_name <- c(
  "ENSG00000133794" = "BMAL1",
  "ENSG00000134852" = "CLOCK",
  "ENSG00000179094" = "PER1",
  "ENSG00000132326" = "PER2",
  "ENSG00000008405" = "CRY1",
  "ENSG00000121671" = "CRY2",
  "ENSG00000126368" = "NR1D1",
  "ENSG00000128274" = "TIMELESS"
)

clean_ids <- sub("\\..*", "", rownames(clock_counts_tcga))
rownames(clock_counts_tcga) <- ensembl_to_name[clean_ids]

cat("Clock gene matrix size:", dim(clock_counts_tcga), "\n")
# Should show: 8 rows x 500+ columns

sample_info <- colData(rse_tcga)

# Get sample type for each sample
# Try this column first:
sample_type <- sample_info$tcga.cgc_sample_sample_type

# Simplify labels
sample_type_simple <- ifelse(
  grepl("Normal", sample_type, ignore.case = TRUE),
  "Normal", "Tumor"
)

table(sample_type_simple)   # check counts

# Get ALL genes count matrix (DESeq2 needs all genes, not just clock genes)
all_counts <- assay(rse_tcga, "counts")

# Remove version from gene names
rownames(all_counts) <- sub("\\..*", "", rownames(all_counts))

# Create metadata table
metadata <- data.frame(
  sample     = colnames(all_counts),
  condition  = sample_type_simple,
  row.names  = colnames(all_counts)
)

cat("Tumor samples:",  sum(metadata$condition == "Tumor"),  "\n")
cat("Normal samples:", sum(metadata$condition == "Normal"), "\n")

dds <- DESeqDataSetFromMatrix(
  countData = all_counts,
  colData   = metadata,
  design    = ~ condition     # compare tumor vs normal
)

# Set reference level — Normal is the baseline
dds$condition <- relevel(dds$condition, ref = "Normal")

cat("DESeq2 object created!\n")
cat("Dimensions:", dim(dds), "\n")

# Keep only genes with at least 10 reads total
keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]

cat("Genes after filtering:", nrow(dds), "\n")

dds <- DESeq(dds)

# Get results: Tumor vs Normal
results_tcga <- results(dds,
                        contrast  = c("condition","Tumor","Normal"),
                        alpha     = 0.05)

cat("DESeq2 complete!\n")
summary(results_tcga)


