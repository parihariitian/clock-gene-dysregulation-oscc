library(recount3)
available_data <- available_projects()
gtex_data <- available_data[available_data$file_source == "gtex", ]
print(gtex_data[, c("project", "oragnism", "file_source")])

all_human_projects <- available_projects()

# Filter out only the GTEx projects
gtex_tissues <- subset(all_human_projects, project_type == "gtex")

# View the names of the available tissues
print(gtex_tissues$project)

human_projects <- available_projects()

# Filter the list to look ONLY at GTEx tissues matching the mouth
gtex_mouth_info <- subset(
  human_projects, 
  project_type == "gtex" & (project == "MOUTH" | project == "SALIVARY_GLAND")
)

print(gtex_mouth_info)

# from this new code start 

if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install("recount3")
BiocManager::install("DESeq2")
install.packages("ggplot2")
install.packages("dplyr")

library(recount3)

# Load ONLY GTEx — bypasses SRA completely
gtex_projects <- available_projects(
  organism   = "human",
  recount3_url = "https://recount-opendata.s3.amazonaws.com/recount3/release"
)

# Filter GTEx only
gtex_only <- subset(gtex_projects, file_source == "gtex")

# See tissue names
print(gtex_only$project)

options(timeout = 600)

rse_gtex <- create_rse(
  subset(gtex_only, project == "SALIVARY_GLAND"),
  recount3_url = "https://recount-opendata.s3.amazonaws.com/recount3/release"
)

# Convert to read counts
assay(rse_gtex, "counts") <- compute_read_counts(rse_gtex)

cat("Samples loaded:", ncol(rse_gtex), "\n")
cat("Genes loaded:",   nrow(rse_gtex), "\n")


# See all available columns in gene info
gene_info <- rowData(rse_gtex)
print(colnames(gene_info))

# Check if gene_name column exists
if ("gene_name" %in% colnames(gene_info)) {
  cat("gene_name column found!\n")
  clock_genes <- c("ARNTL","CLOCK","PER1","PER2",
                   "CRY1","CRY2","NR1D1","TIMELESS")
  clock_idx <- which(gene_info$gene_name %in% clock_genes)
  cat("Clock genes found:", length(clock_idx), "\n")
  cat("Names:", gene_info$gene_name[clock_idx], "\n")
}

clock_counts <- assay(rse_gtex, "counts")[clock_idx, ]
print(rownames(clock_counts))

library(ggplot2)
library(tidyr)

# Map Ensembl ID (without version) to gene name
ensembl_to_name <- c(
  "ENSG00000133794" = "BMAL1",
  "ENSG00000121671" = "CRY2",
  "ENSG00000111602" = "TIMELESS",
  "ENSG00000008405" = "CRY1",
  "ENSG00000179094" = "PER1",
  "ENSG00000126368" = "NR1D1",
  "ENSG00000132326" = "PER2",
  "ENSG00000134852" = "CLOCK"
)

# Remove version number from row names (.17, .11 etc)
clean_ids <- sub("\\..*", "", rownames(clock_counts))

# Rename rows with gene names
rownames(clock_counts) <- ensembl_to_name[clean_ids]

cat("Gene names now:\n")
print(rownames(clock_counts))


# Log normalize
clock_log  <- log2(clock_counts + 1)

# Reshape to long format for ggplot
clock_df   <- as.data.frame(t(clock_log))
clock_long <- pivot_longer(clock_df,
                           cols      = everything(),
                           names_to  = "Gene",
                           values_to = "Expression")

# Plot
ggplot(clock_long,
       aes(x    = reorder(Gene, -Expression, median),
           y    = Expression,
           fill = Gene)) +
  geom_boxplot(outlier.size = 0.8,
               alpha = 0.85,
               width = 0.6) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1,
                                   face = "bold"),
    legend.position = "none",
    plot.title      = element_text(face = "bold",
                                   hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5,
                                   color = "grey50")
  ) +
  labs(
    title    = "Clock Gene Expression — GTEx Salivary Gland",
    subtitle = "Healthy normal tissue baseline (n = 178 samples)",
    x        = "Clock Gene",
    y        = "log2(count + 1)"
  ) +
  scale_fill_brewer(palette = "Set2")

ggsave("GTEx_clock_genes_salivary.png",
       width = 8, height = 5, dpi = 150)
cat("Plot saved!\n")


if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install("ArrayExpress")





library(recount3)

# ── Get all available projects ────────────────────────────────
message("Fetching available projects...")

gtex_projects <- available_projects()

# ── Filter only GTEx projects ─────────────────────────────────
gtex_only <- gtex_projects %>%
  filter(file_source == "gtex")

# ── Print all GTEx tissues ────────────────────────────────────
message("\nAll available GTEx tissues:")
print(gtex_only[, c("project", "n_samples")])

# ── Search specifically for salivary gland ────────────────────
message("\nSearching for Salivary Gland:")
salivary <- gtex_only %>%
  filter(grepl("salivary|SALIVARY", project, ignore.case = TRUE))

print(salivary)


# ── Load required libraries ────────────────────────────────────
library(recount3)
library(SummarizedExperiment)
library(tidyverse)

# ── STEP 1: Get GTEx Salivary Gland project ───────────────────
message("Fetching GTEx Salivary Gland project info...")

gtex_projects <- available_projects()

gtex_only <- gtex_projects %>%
  filter(file_source == "gtex")

# Get salivary gland project info
salivary_project <- gtex_only %>%
  filter(project == "SALIVARY_GLAND")

print(salivary_project)

# ── STEP 2: Create RSE object ─────────────────────────────────
message("\nDownloading GTEx Salivary Gland data...")

rse_salivary <- create_rse(
  project_info = salivary_project
)

message("Download complete!")
message(paste("Dimensions:", 
              nrow(rse_salivary), "genes x",
              ncol(rse_salivary), "samples"))

# ── STEP 3: Check available assays ────────────────────────────
message("\nAvailable assays:")
print(assayNames(rse_salivary))

# ── STEP 4: Extract raw counts ────────────────────────────────
message("\nExtracting raw counts...")

# recount3 stores counts as read counts — convert to raw counts
counts_salivary <- transform_counts(rse_salivary)

message(paste("Count matrix dimensions:",
              nrow(counts_salivary), "genes x",
              ncol(counts_salivary), "samples"))

# ── STEP 5: Filter protein coding genes only ──────────────────
message("\nFiltering protein coding genes...")

# Extract gene information from rowData
gene_info <- as.data.frame(rowData(rse_salivary))

# Check available columns in gene info
message("Gene info columns:")
print(colnames(gene_info))

# Check gene types available
message("\nGene types available:")
print(table(gene_info$gene_type, useNA = "ifany"))


# ── STEP 6: Filter protein coding genes only ──────────────────
message("Filtering protein coding genes...")

# Get protein coding gene IDs
protein_coding_genes <- gene_info %>%
  filter(gene_type == "protein_coding") %>%
  rownames()

# Remove Ensembl version numbers
protein_coding_genes <- gsub("\\..*", "", protein_coding_genes)

message(paste("Total protein coding genes:", length(protein_coding_genes)))

# Remove version numbers from count matrix rownames too
rownames(counts_salivary) <- gsub("\\..*", "", rownames(counts_salivary))

# Filter count matrix
counts_salivary_pc <- counts_salivary[
  rownames(counts_salivary) %in% protein_coding_genes, ]

message(paste("Matrix after filtering:",
              nrow(counts_salivary_pc), "genes x",
              ncol(counts_salivary_pc), "samples"))

# ── STEP 7: Extract metadata ───────────────────────────────────
message("\nExtracting metadata...")

metadata_salivary <- as.data.frame(colData(rse_salivary))

# Check all available columns
message("Available metadata columns:")
print(colnames(metadata_salivary))


# ── STEP 8: Select relevant metadata columns ──────────────────
message("Preparing metadata...")

metadata_salivary_clean <- metadata_salivary %>%
  select(
    # Sample identifiers
    external_id,              # Sample ID
    gtex.subjid,              # Subject ID
    gtex.sampid,              # GTEx sample ID
    
    # Biological information
    gtex.sex,                 # Sex (1=Male, 2=Female)
    gtex.age,                 # Age group
    gtex.smts,                # Tissue type broad
    gtex.smtsd,               # Tissue type detailed
    
    # Technical information
    gtex.smnabtch,            # Batch ID
    gtex.smnabtcht,           # Batch type
    gtex.smrin,               # RNA integrity number
    gtex.smrdlgth,            # Read length
    gtex.smmaprt,             # Mapping rate
    gtex.smrdttl,             # Total reads
    gtex.smafrze               # Analysis freeze group
  ) %>%
  mutate(
    # Add Condition — all GTEx samples are Normal
    Condition = "Normal",
    
    # Add Site Label
    Site_Label = "Salivary_Gland",
    
    # Add dataset source
    Dataset = "GTEx",
    
    # Convert sex to readable format
    Sex = case_when(
      gtex.sex == 1 ~ "Male",
      gtex.sex == 2 ~ "Female",
      TRUE          ~ "Unknown"
    )
  )

# Check final metadata
message("\nMetadata dimensions:")
message(paste(nrow(metadata_salivary_clean), "samples x",
              ncol(metadata_salivary_clean), "columns"))

message("\nTissue type breakdown:")
print(table(metadata_salivary_clean$gtex.smtsd, useNA = "ifany"))

message("\nSex breakdown:")
print(table(metadata_salivary_clean$Sex, useNA = "ifany"))

message("\nAge breakdown:")
print(table(metadata_salivary_clean$gtex.age, useNA = "ifany"))

# ── STEP 9: Validate count matrix and metadata match ──────────
message("\nValidating count matrix and metadata...")

# Make sure columns match
message(paste("Count matrix samples:", ncol(counts_salivary_pc)))
message(paste("Metadata samples:", nrow(metadata_salivary_clean)))

# Reorder metadata to match count matrix columns
metadata_salivary_clean <- metadata_salivary_clean[
  match(colnames(counts_salivary_pc),
        metadata_salivary_clean$external_id), ]

message(paste("Validation:",
              all(colnames(counts_salivary_pc) ==
                    metadata_salivary_clean$external_id)))

# ── STEP 10: Save output files ────────────────────────────────
output_dir <- "GTEx_Salivary_Gland"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Save raw counts matrix
write.csv(
  counts_salivary_pc,
  file.path(output_dir, "GTEx_Salivary_Gland_Raw_Counts.csv"),
  row.names = TRUE
)
message("Saved: GTEx_Salivary_Gland_Raw_Counts.csv")

# Save metadata
write.csv(
  metadata_salivary_clean,
  file.path(output_dir, "GTEx_Salivary_Gland_Metadata.csv"),
  row.names = FALSE
)
message("Saved: GTEx_Salivary_Gland_Metadata.csv")

# ── STEP 11: Final summary ────────────────────────────────────
message("\n=== ALL DONE ===")
message(paste("Files saved in:", output_dir))
message("\nFinal matrix:")
message(paste("Genes:", nrow(counts_salivary_pc)))
message(paste("Samples:", ncol(counts_salivary_pc)))
message("\nFiles created:")
message("  GTEx_Salivary_Gland_Raw_Counts.csv")
message("  GTEx_Salivary_Gland_Metadata.csv")

print(rownames(counts_salivary_pc)[1:10])

# Check how many rows are all zero
zero_rows <- rowSums(counts_salivary_pc) == 0
message(paste("Total zero rows:", sum(zero_rows)))
message(paste("Non-zero rows:", sum(!zero_rows)))

# ── Remove zero count genes ────────────────────────────────────
message("Removing unexpressed genes...")
message(paste("Before:", nrow(counts_salivary_pc), "genes"))

# Keep only genes expressed in at least 1 sample
counts_salivary_pc <- counts_salivary_pc[
  rowSums(counts_salivary_pc) > 0, ]

message(paste("After:", nrow(counts_salivary_pc), "genes"))
message(paste("Removed:", 22321 - nrow(counts_salivary_pc),
              "unexpressed genes"))

# ── Overwrite saved CSV with clean version ────────────────────
write.csv(
  counts_salivary_pc,
  file.path(output_dir, "GTEx_Salivary_Gland_Raw_Counts.csv"),
  row.names = TRUE
)

message("Updated CSV saved successfully!")
message(paste("Final matrix:",
              nrow(counts_salivary_pc), "genes x",
              ncol(counts_salivary_pc), "samples"))