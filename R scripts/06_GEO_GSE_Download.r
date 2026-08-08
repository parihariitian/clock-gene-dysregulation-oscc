## first set a directory where you want to save you data using setwd() and check a directory using getwd()


# for ID GSE184616

# ── Load required libraries ────────────────────────────────────
library(GEOquery)
library(tidyverse)

# ── Download GSE184616 information ────────────────────────────
message("Downloading GSE184616 information...")

gse <- getGEO("GSE184616", GSEMatrix = TRUE)

# ── Check structure ────────────────────────────────────────────
message("\nNumber of platforms:")
print(length(gse))

# ── Extract data ───────────────────────────────────────────────
gse_data <- gse[[1]]

# ── Basic information ──────────────────────────────────────────
message("\n=== BASIC INFORMATION ===")
message(paste("Total samples :", ncol(gse_data)))
message(paste("Total features:", nrow(gse_data)))

# ── Check expression data ──────────────────────────────────────
message("\nExpression data (first 5 rows, first 3 columns):")
print(exprs(gse_data)[1:5, 1:3])

# ── Extract metadata ───────────────────────────────────────────
metadata_geo <- pData(gse_data)

# ── Print all column names ─────────────────────────────────────
message("\nAll metadata columns:")
print(colnames(metadata_geo))

# ── Print key metadata ─────────────────────────────────────────
message("\nKey metadata info:")
print(metadata_geo[, c("title",
                       "geo_accession",
                       "source_name_ch1",
                       "characteristics_ch1")])

# ── Check experiment information ──────────────────────────────
message("\nExperiment information:")
print(experimentData(gse_data))


# ── Check supplementary files ─────────────────────────────────
message("Checking supplementary files...")

suppl_files <- getGEOSuppFiles("GSE184616",
                               makeDirectory = TRUE,
                               fetch_files = FALSE)
print(suppl_files)

# ── Check metadata only ────────────────────────────────────────
metadata_geo <- pData(gse_data)

message("\nAll metadata columns:")
print(colnames(metadata_geo))

message("\nKey metadata:")
print(metadata_geo[, c("title",
                       "geo_accession",
                       "source_name_ch1",
                       "characteristics_ch1")])


# ── Download unnormalised count matrix ────────────────────────
message("Downloading unnormalised gene counts...")

# Download supplementary files
getGEOSuppFiles("GSE184616",
                makeDirectory = TRUE,
                fetch_files = TRUE)

# ── Read count matrix ─────────────────────────────────────────
message("Reading count matrix...")

counts_geo <- read.table(
  "GSE184616/GSE184616_unnormalisedGeneCounts.txt.gz",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  check.names = FALSE
)

message(paste("Count matrix dimensions:",
              nrow(counts_geo), "genes x",
              ncol(counts_geo), "samples"))

# Check first few rows and columns
message("\nFirst 5 rows, first 3 columns:")
print(counts_geo[1:5, 1:3])

# Check column names
message("\nColumn names:")
print(colnames(counts_geo))



# ── STEP 1: Prepare metadata from pData ───────────────────────
message("Preparing metadata...")

metadata_geo_clean <- metadata_geo %>%
  select(
    # Sample identifiers
    title,
    geo_accession,
    source_name_ch1,        # Tissue site
    characteristics_ch1,    # Patient diagnosis
    characteristics_ch1.1,  # Age
    characteristics_ch1.2,  # Condition
    characteristics_ch1.3,  # Gender
    characteristics_ch1.4,  # Patient ID
    characteristics_ch1.5,  # Smoking
    characteristics_ch1.6   # Tissue
  ) %>%
  # Rename columns for clarity
  rename(
    Sample_ID   = title,
    GEO_ID      = geo_accession,
    Tissue_Site = source_name_ch1,
    Diagnosis   = characteristics_ch1,
    Age         = characteristics_ch1.1,
    Condition   = characteristics_ch1.2,
    Gender      = characteristics_ch1.3,
    Patient_ID  = characteristics_ch1.4,
    Smoking     = characteristics_ch1.5,
    Tissue      = characteristics_ch1.6
  ) %>%
  mutate(
    # Clean Age column — remove "age: " prefix
    Age = gsub("age: ", "", Age),
    
    # Clean Condition column
    Condition = gsub("condition: ", "", Condition),
    Condition = case_when(
      grepl("normal|Normal", Condition) ~ "Normal",
      grepl("tumor|Tumor|cancer|Cancer", Condition) ~ "Tumor",
      TRUE ~ Condition
    ),
    
    # Clean Gender column
    Gender = gsub("gender: ", "", Gender),
    
    # Clean Patient ID
    Patient_ID = gsub("patient id: ", "", Patient_ID),
    
    # Clean Smoking
    Smoking = gsub("smoking: ", "", Smoking),
    
    # Clean Tissue
    Tissue = gsub("tissue: ", "", Tissue),
    
    # Clean Diagnosis
    Diagnosis = gsub("patient diagnosis: ", "", Diagnosis),
    
    # Add dataset source
    Dataset = "GSE184616",
    
    # Add Site Group based on source_name_ch1
    Primary_Site_Group = case_when(
      Tissue_Site == "Tongue"                  ~ "Tongue",
      Tissue_Site == "Floor of mouth"          ~ "Floor_of_Mouth",
      Tissue_Site == "Gingivolingual sulcus"   ~ "Gum",
      Tissue_Site == "Palatal mucosa to maxilla" ~ "Palate",
      TRUE                                     ~ "Other"
    )
  )

# ── STEP 2: Check metadata ────────────────────────────────────
message("\nCondition breakdown:")
print(table(metadata_geo_clean$Condition, useNA = "ifany"))

message("\nTissue site breakdown:")
print(table(metadata_geo_clean$Tissue_Site,
            metadata_geo_clean$Condition,
            useNA = "ifany"))

message("\nPrimary_Site_Group breakdown:")
print(table(metadata_geo_clean$Primary_Site_Group,
            metadata_geo_clean$Condition,
            useNA = "ifany"))

message("\nGender breakdown:")
print(table(metadata_geo_clean$Gender, useNA = "ifany"))

message("\nAge breakdown:")
print(table(metadata_geo_clean$Age, useNA = "ifany"))

message("\nSmoking breakdown:")
print(table(metadata_geo_clean$Smoking, useNA = "ifany"))

# ── STEP 3: Check gene ID type ────────────────────────────────
message("\nChecking gene IDs (first 10 rownames):")
print(rownames(counts_geo)[1:10])

# ── STEP 4: Filter protein coding genes ───────────────────────
# Gene IDs are gene symbols — need biomaRt to get gene type
message("\nInstalling biomaRt if needed...")
if (!requireNamespace("biomaRt", quietly = TRUE)) {
  BiocManager::install("biomaRt")
}
library(biomaRt)

# Use protein coding genes we already have from TCGA data
# We already filtered protein coding genes in TCGA script
# Extract those gene names and use here

# Get protein coding gene list from TCGA rowData
gene_info_tcga <- as.data.frame(rowData(data_prepared))

# Get protein coding gene names
protein_coding_symbols <- gene_info_tcga %>%
  filter(gene_type == "protein_coding") %>%
  pull(gene_name)   # gene_name column has gene symbols

message(paste("Protein coding genes from TCGA:",
              length(protein_coding_symbols)))

# Filter GEO count matrix using these gene symbols
counts_geo_pc <- counts_geo[
  rownames(counts_geo) %in% protein_coding_symbols, ]

message(paste("Before filter:", nrow(counts_geo), "genes"))
message(paste("After filter :", nrow(counts_geo_pc), "genes"))

# ── STEP 5: Validate metadata matches count matrix ────────────
message("\nValidating sample order...")

# Make sure metadata rownames match count matrix colnames
metadata_geo_clean <- metadata_geo_clean[
  match(colnames(counts_geo_pc),
        metadata_geo_clean$Sample_ID), ]

message(paste("Validation:",
              all(colnames(counts_geo_pc) ==
                    metadata_geo_clean$Sample_ID)))

# ── STEP 6: Save output files ─────────────────────────────────
output_dir <- "GSE184616_Matrices"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Save ALL SITES combined count matrix
write.csv(
  counts_geo_pc,
  file.path(output_dir, "ALL_SITES_Raw_Counts.csv"),
  row.names = TRUE
)

# ── Re-save ALL SITES metadata with fixed Condition ───────────
write.csv(
  metadata_geo_clean,
  file.path(output_dir, "ALL_SITES_Metadata.csv"),
  row.names = FALSE
)
message("Saved: ALL_SITES_Metadata.csv updated!")

# ── Re-save per site files with fixed Condition ───────────────
unique_sites <- sort(unique(metadata_geo_clean$Primary_Site_Group))
unique_sites <- unique_sites[!is.na(unique_sites) & unique_sites != ""]

for (site in unique_sites) {
  
  site_meta <- metadata_geo_clean %>%
    filter(Primary_Site_Group == site)
  
  n_tumor  <- sum(site_meta$Condition == "Tumor",  na.rm = TRUE)
  n_normal <- sum(site_meta$Condition == "Normal", na.rm = TRUE)
  
  # Count matrix for this site
  site_counts <- counts_geo_pc[,
                               site_meta$Sample_ID,
                               drop = FALSE]
  
  # Clean filename
  clean_name <- gsub("[^[:alnum:] ]", "", site)
  clean_name <- gsub("\\s+", "_", trimws(clean_name))
  clean_name <- gsub("__+", "_", clean_name)
  
  # Save count matrix
  write.csv(
    site_counts,
    file.path(output_dir, paste0(clean_name, "_Raw_Counts.csv")),
    row.names = TRUE
  )
  
  # Save metadata
  write.csv(
    site_meta,
    file.path(output_dir, paste0(clean_name, "_Metadata.csv")),
    row.names = FALSE
  )
  
  message(paste0("Saved: ", site,
                 "  (Tumor=", n_tumor,
                 ", Normal=", n_normal,
                 ", Total=", nrow(site_meta), ")"))
}

message("\n=== ALL DONE ===")
message("\nFinal summary:")
print(table(metadata_geo_clean$Primary_Site_Group,
            metadata_geo_clean$Condition))

# ── Fix Condition column ───────────────────────────────────────
metadata_geo_clean <- metadata_geo_clean %>%
  mutate(
    Condition = case_when(
      # N in sample name = Normal
      grepl("-N$", Sample_ID) ~ "Normal",
      # P in sample name = Tumor
      grepl("-P$", Sample_ID) ~ "Tumor",
      TRUE ~ "Unknown"
    ),
    Condition = as.factor(Condition)
  )

# Check fixed condition
message("Fixed Condition breakdown:")
print(table(metadata_geo_clean$Condition, useNA = "ifany"))

message("\nFixed breakdown by site:")
print(table(metadata_geo_clean$Primary_Site_Group,
            metadata_geo_clean$Condition))



#### this for GSE186775


# ── Load required libraries ────────────────────────────────────
library(GEOquery)
library(tidyverse)

# ── Download GSE186775 information ────────────────────────────
message("Downloading GSE186775 information...")

gse2 <- getGEO("GSE186775", GSEMatrix = TRUE)

# ── Check structure ────────────────────────────────────────────
message("\nNumber of platforms:")
print(length(gse2))

# ── Extract data ───────────────────────────────────────────────
gse2_data <- gse2[[1]]

# ── Basic information ──────────────────────────────────────────
message("\n=== BASIC INFORMATION ===")
message(paste("Total samples :", ncol(gse2_data)))
message(paste("Total features:", nrow(gse2_data)))

# ── Extract metadata ───────────────────────────────────────────
metadata_geo2 <- pData(gse2_data)

# ── Print all column names ─────────────────────────────────────
message("\nAll metadata columns:")
print(colnames(metadata_geo2))

# ── Print key metadata ─────────────────────────────────────────
message("\nKey metadata info:")
print(metadata_geo2[, c("title",
                        "geo_accession",
                        "source_name_ch1",
                        "characteristics_ch1")])

# ── Check experiment information ──────────────────────────────
message("\nExperiment information:")
print(experimentData(gse2_data))

# ── Check supplementary files ─────────────────────────────────
message("\nChecking supplementary files...")
suppl_files2 <- getGEOSuppFiles("GSE186775",
                                makeDirectory = TRUE,
                                fetch_files = FALSE)
print(suppl_files2[, c("fname", "url")])

# ── Check title and description of GSE186775 ──────────────────
message("Checking dataset title and description...")

# Print experiment data
print(experimentData(gse2_data))

# Print abstract
message("\nAbstract:")
print(abstract(gse2_data))


# ── Download supplementary count file ─────────────────────────
message("Downloading raw gene counts...")

getGEOSuppFiles("GSE186775",
                makeDirectory = TRUE,
                fetch_files = TRUE)

# ── Read count matrix ─────────────────────────────────────────
message("Reading count matrix...")

counts_geo2 <- read.table(
  "GSE186775/GSE186775_Raw_gene_count_with_symbol.txt.gz",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  check.names = FALSE
)

message(paste("Count matrix dimensions:",
              nrow(counts_geo2), "genes x",
              ncol(counts_geo2), "samples"))

# Check first few rows
message("\nFirst 5 rows, first 3 columns:")
print(counts_geo2[1:5, 1:3])

# Check column names
message("\nColumn names:")
print(colnames(counts_geo2))

# ── STEP 1: Clean count matrix ────────────────────────────────
message("Cleaning count matrix...")

# Remove Symbol and description columns — keep only count columns
counts_geo2_clean <- counts_geo2 %>%
  select(-Symbol, -description)

message(paste("Clean matrix dimensions:",
              nrow(counts_geo2_clean), "genes x",
              ncol(counts_geo2_clean), "samples"))

# Check first few rows
message("\nFirst 5 rows, first 3 columns:")
print(counts_geo2_clean[1:5, 1:3])

# ── Check duplicates before fixing ────────────────────────────
message("Checking duplicates...")

# Check how many duplicates exist
dup_count <- sum(duplicated(rownames(counts_geo2_clean)))
message(paste("Duplicate rownames:", dup_count))

# Check what MSTRG is
mstrg_rows <- counts_geo2_clean[
  grepl("MSTRG", rownames(counts_geo2_clean)), ]
message(paste("MSTRG rows:", nrow(mstrg_rows)))

# ── Fix Step 1: Remove MSTRG rows (not real genes) ────────────
# MSTRG = StringTie assembled transcripts — not real gene IDs
counts_geo2_clean <- counts_geo2_clean[
  !grepl("MSTRG", rownames(counts_geo2_clean)), ]

message(paste("After MSTRG removal:", nrow(counts_geo2_clean), "genes"))

# ── Fix Step 2: Remove version numbers ────────────────────────
# First check if duplicates exist after version removal
test_rownames <- gsub("\\..*", "", rownames(counts_geo2_clean))
dup_after <- sum(duplicated(test_rownames))
message(paste("Duplicates after version removal:", dup_after))

# Keep only first occurrence of each gene ID
counts_geo2_clean <- counts_geo2_clean[
  !duplicated(test_rownames), ]

# Now safely remove version numbers
rownames(counts_geo2_clean) <- gsub("\\..*", "",
                                    rownames(counts_geo2_clean))

message(paste("Final clean matrix:",
              nrow(counts_geo2_clean), "genes x",
              ncol(counts_geo2_clean), "samples"))

# ── STEP 3: Filter protein coding genes ───────────────────────
message("\nFiltering protein coding genes...")

protein_coding_ensembl <- gene_info_tcga %>%
  filter(gene_type == "protein_coding") %>%
  rownames()

# Remove version numbers from TCGA gene IDs
protein_coding_ensembl <- gsub("\\..*", "", protein_coding_ensembl)

message(paste("Protein coding genes available:",
              length(protein_coding_ensembl)))

# Filter count matrix
counts_geo2_pc <- counts_geo2_clean[
  rownames(counts_geo2_clean) %in% protein_coding_ensembl, ]

message(paste("Before filter:", nrow(counts_geo2_clean), "genes"))
message(paste("After filter :", nrow(counts_geo2_pc), "genes"))

# ── STEP 2: Remove Ensembl version numbers ────────────────────
message("Removing Ensembl version numbers...")
rownames(counts_geo2_clean) <- gsub("\\..*", "",
                                    rownames(counts_geo2_clean))

# ── STEP 3: Filter protein coding genes ───────────────────────
message("\nFiltering protein coding genes...")

# Use protein coding Ensembl IDs from TCGA rowData
protein_coding_ensembl <- gene_info_tcga %>%
  filter(gene_type == "protein_coding") %>%
  rownames()

# Remove version numbers from TCGA gene IDs
protein_coding_ensembl <- gsub("\\..*", "", protein_coding_ensembl)

message(paste("Protein coding genes available:",
              length(protein_coding_ensembl)))

# Filter count matrix
counts_geo2_pc <- counts_geo2_clean[
  rownames(counts_geo2_clean) %in% protein_coding_ensembl, ]

message(paste("Before filter:", nrow(counts_geo2_clean), "genes"))
message(paste("After filter :", nrow(counts_geo2_pc), "genes"))

# ── STEP 4: Prepare metadata ──────────────────────────────────
message("\nPreparing metadata...")

metadata_geo2_clean <- data.frame(
  Sample_ID  = colnames(counts_geo2_pc),
  Condition  = ifelse(grepl("^C", colnames(counts_geo2_pc)),
                      "Tumor", "Normal"),
  Site_Label = "Oral cavity",
  Primary_Site_Group = "Oral_Cavity",
  Dataset    = "GSE186775",
  stringsAsFactors = FALSE
)

# Add patient ID
metadata_geo2_clean$Patient_ID <- gsub("C|N", "",
                                       metadata_geo2_clean$Sample_ID)

message("\nMetadata preview:")
print(metadata_geo2_clean)

message("\nCondition breakdown:")
print(table(metadata_geo2_clean$Condition, useNA = "ifany"))

# ── STEP 5: Validate sample order ─────────────────────────────
message("\nValidating sample order...")
message(paste("Validation:",
              all(colnames(counts_geo2_pc) ==
                    metadata_geo2_clean$Sample_ID)))

# ── STEP 6: Save output files ─────────────────────────────────
output_dir2 <- "GSE186775_Matrices"
if (!dir.exists(output_dir2)) dir.create(output_dir2)

# Save count matrix
write.csv(
  counts_geo2_pc,
  file.path(output_dir2, "GSE186775_Raw_Counts.csv"),
  row.names = TRUE
)

# Save metadata
write.csv(
  metadata_geo2_clean,
  file.path(output_dir2, "GSE186775_Metadata.csv"),
  row.names = FALSE
)

# ── STEP 7: Final summary ─────────────────────────────────────
message("\n=== ALL DONE ===")
message(paste("Files saved in:", output_dir2))
message(paste("Genes   :", nrow(counts_geo2_pc)))
message(paste("Samples :", ncol(counts_geo2_pc)))
message("\nFinal summary:")
print(table(metadata_geo2_clean$Condition))
# ── Fix — use base R to remove Symbol and description columns ──
message("Cleaning count matrix...")

# Remove Symbol and description columns using base R
counts_geo2_clean <- counts_geo2[, !colnames(counts_geo2) %in% 
                                   c("Symbol", "description")]

message(paste("Clean matrix dimensions:",
              nrow(counts_geo2_clean), "genes x",
              ncol(counts_geo2_clean), "samples"))

# Check first few rows
message("\nFirst 5 rows, first 3 columns:")
print(counts_geo2_clean[1:5, 1:3])

# Check column names
message("\nColumn names:")
print(colnames(counts_geo2_clean))



