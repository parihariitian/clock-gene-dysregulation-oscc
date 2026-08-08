library(TCGAbiolinks)
library(SummarizedExperiment)
library(tidyverse)

# ── STEP 1: Query CPTAC-3 RNA-seq data ────────────────────────
message("Querying CPTAC-3 RNA-seq data...")

query_cptac <- GDCquery(
  project = "CPTAC-3",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  experimental.strategy = "RNA-Seq"
  # tissue.type removed — we will filter manually after
)

# ── STEP 2: Check what we got ─────────────────────────────────
results <- getResults(query_cptac)

message(paste("Total samples in CPTAC-3 RNA-seq:", nrow(results)))

# Check tissue or organ of origin values
message("\nAll tissue_or_organ_of_origin values:")
print(table(results$tissue_or_organ_of_origin, useNA = "ifany"))

# Check sample type values
message("\nSample type values:")
print(table(results$sample_type, useNA = "ifany"))







library(TCGAbiolinks)
library(SummarizedExperiment)
library(tidyverse)

# ── STEP 1: Query ─────────────────────────────────────────────
message("Querying CPTAC-3 RNA-seq data...")

query_cptac <- GDCquery(
  project = "CPTAC-3",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  experimental.strategy = "RNA-Seq"
)

# ── STEP 2: Get results table ─────────────────────────────────
results <- getResults(query_cptac)

# ── STEP 3: Define exact tissue sites ─────────────────────────
exact_tissue_sites_cptac <- c(
  "Tongue, NOS",
  "Cheek mucosa",
  "Floor of mouth, NOS",
  "Gum, NOS",
  "Overlapping lesion of lip, oral cavity and pharynx",
  "Lip, NOS"
)

# Print what we are using
message("\n========================================")
message("CPTAC-3 tissue_or_organ_of_origin values used:")
message("----------------------------------------")
for (i in seq_along(exact_tissue_sites_cptac)) {
  message(paste0("  [", i, "] ", exact_tissue_sites_cptac[i]))
}
message("----------------------------------------")
message(paste("Total tissue sites:", length(exact_tissue_sites_cptac)))
message("========================================\n")

# ── STEP 4: Filter by sample type only (tissue info baad mein milegi) ──
filtered_results <- results %>%
  filter(
    grepl("Primary Tumor|Solid Tissue Normal", sample_type)
  )

message(paste("Samples after sample_type filter:", nrow(filtered_results)))
print(table(filtered_results$sample_type, useNA = "ifany"))

# ── STEP 5: Download ALL filtered samples ─────────────────────
message("\nDownloading CPTAC-3 data...")

query_cptac_filtered <- GDCquery(
  project = "CPTAC-3",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  experimental.strategy = "RNA-Seq",
  barcode = filtered_results$cases
)

GDCdownload(
  query_cptac_filtered,
  method = "api",
  files.per.chunk = 5
)

# ── STEP 6: Prepare ───────────────────────────────────────────
message("Preparing data object...")
data_prepared_cptac <- GDCprepare(query_cptac_filtered)

# ── STEP 7: Extract metadata ──────────────────────────────────
message("Extracting metadata...")
metadata_cptac <- as.data.frame(colData(data_prepared_cptac))

# Fix list columns
for (col in c("tissue_or_organ_of_origin", "primary_site",
              "site_of_resection_or_biopsy", "sample_type")) {
  if (col %in% colnames(metadata_cptac)) {
    metadata_cptac[[col]] <- sapply(
      metadata_cptac[[col]],
      function(x) as.character(x)[1]
    )
  }
}

# NOW check tissue values — 
message("\nAll tissue_or_organ_of_origin values in downloaded data:")
print(table(metadata_cptac$tissue_or_organ_of_origin, useNA = "ifany"))

message("\nSample type values:")
print(table(metadata_cptac$sample_type, useNA = "ifany"))



# ── STEP 8: Assign Condition + Groups ─────────────────────────
metadata_cptac <- metadata_cptac %>%
  mutate(
    # Condition
    Condition = case_when(
      grepl("Solid Tissue Normal", sample_type) ~ "Normal",
      grepl("Primary Tumor",       sample_type) ~ "Tumor",
      TRUE                                      ~ "Other"
    ),
    Condition = as.factor(Condition),
    
    # Site Label
    Site_Label = tissue_or_organ_of_origin,
    
    # Primary Site Group
    Primary_Site_Group = case_when(
      Site_Label == "Tongue, NOS"
      ~ "Tongue",
      Site_Label == "Floor of mouth, NOS"
      ~ "Floor_of_Mouth",
      Site_Label == "Gum, NOS"
      ~ "Gum",
      Site_Label == "Hard palate"
      ~ "Palate",
      Site_Label == "Cheek mucosa"
      ~ "Cheek_Mucosa",
      Site_Label == "Lip, NOS"
      ~ "Lip",
      Site_Label == "Overlapping lesion of lip, oral cavity and pharynx"
      ~ "Other_and_ill_defined",
      TRUE ~ "CHECK_THIS"
    )
  )

# ── STEP 9: Validation ────────────────────────────────────────
message("\n=== SAMPLE DISTRIBUTION ===")
message("By Primary_Site_Group:")
print(table(metadata_cptac$Primary_Site_Group,
            metadata_cptac$Condition,
            useNA = "ifany"))

message(paste("\nTotal samples:", nrow(metadata_cptac)))

# Safety net check
check <- metadata_cptac %>% filter(Primary_Site_Group == "CHECK_THIS")
if (nrow(check) > 0) {
  message("WARNING — unmapped samples:")
  print(table(check$tissue_or_organ_of_origin))
} else {
  message("✓ All samples correctly mapped.")
}

# ── STEP 10: Build count matrix ───────────────────────────────
raw_counts_cptac <- assays(data_prepared_cptac)[["unstranded"]]

# Keep only filtered samples
metadata_cptac <- metadata_cptac %>%
  filter(Condition %in% c("Tumor", "Normal"))

cptac_counts <- raw_counts_cptac[,
                                 metadata_cptac$barcode,
                                 drop = FALSE]

# Remove Ensembl version numbers
rownames(cptac_counts) <- gsub("\\..*", "", rownames(cptac_counts))

# Reorder metadata
metadata_cptac <- metadata_cptac[
  match(colnames(cptac_counts), metadata_cptac$barcode), ]

message(paste("\nFinal matrix:",
              nrow(cptac_counts), "genes x",
              ncol(cptac_counts), "samples"))
message(paste("Barcode validation:",
              all(colnames(cptac_counts) == metadata_cptac$barcode)))

# ── STEP 11: Save files ───────────────────────────────────────
output_dir <- "CPTAC3_Oral_Matrices"
if (!dir.exists(output_dir)) dir.create(output_dir)

meta_cols <- c("barcode", "Condition", "Site_Label",
               "Primary_Site_Group",
               "tissue_or_organ_of_origin",
               "primary_site",
               "sample_type")

# ALL SITES combined
write.csv(
  cptac_counts,
  file.path(output_dir, "ALL_SITES_Raw_Counts.csv"),
  row.names = TRUE
)
write.csv(
  metadata_cptac %>% select(all_of(meta_cols)),
  file.path(output_dir, "ALL_SITES_Metadata.csv"),
  row.names = FALSE
)
message("Saved: ALL_SITES combined")

# Per site files
unique_sites <- sort(unique(metadata_cptac$Primary_Site_Group))
unique_sites <- unique_sites[!is.na(unique_sites) & unique_sites != ""]

for (site in unique_sites) {
  
  site_meta <- metadata_cptac %>%
    filter(Primary_Site_Group == site)
  
  n_tumor  <- sum(site_meta$Condition == "Tumor",  na.rm = TRUE)
  n_normal <- sum(site_meta$Condition == "Normal", na.rm = TRUE)
  
  if (nrow(site_meta) < 1) {
    message(paste("Skipping:", site, "— 0 samples"))
    next
  }
  
  if (n_normal == 0) {
    message(paste("Note:", site, "— no normal samples"))
  }
  
  site_counts <- cptac_counts[, site_meta$barcode, drop = FALSE]
  
  clean_name <- gsub("[^[:alnum:] ]", "", site)
  clean_name <- gsub("\\s+", "_", trimws(clean_name))
  clean_name <- gsub("__+", "_", clean_name)
  
  write.csv(
    site_counts,
    file.path(output_dir, paste0(clean_name, "_Raw_Counts.csv")),
    row.names = TRUE
  )
  write.csv(
    site_meta %>% select(all_of(meta_cols)),
    file.path(output_dir, paste0(clean_name, "_Metadata.csv")),
    row.names = FALSE
  )
  
  message(paste0("Saved: ", site,
                 "  (Tumor=", n_tumor,
                 ", Normal=", n_normal,
                 ", Total=", nrow(site_meta), ")"))
}

message("\n=== ALL DONE ===")
message(paste("Files saved in:", output_dir))
message("\nFinal summary:")
print(table(metadata_cptac$Primary_Site_Group,
            metadata_cptac$Condition))
message(paste("Total samples queried:", nrow(filtered_results)))

test_barcodes <- filtered_results$cases[1:5]

query_test <- GDCquery(
  project = "CPTAC-3",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  experimental.strategy = "RNA-Seq",
  barcode = test_barcodes
)

GDCdownload(
  query_test,
  method = "api",
  files.per.chunk = 5
)

data_test <- GDCprepare(query_test)
metadata_test <- as.data.frame(colData(data_test))

# Fix list columns
for (col in c("tissue_or_organ_of_origin", "primary_site",
              "site_of_resection_or_biopsy", "sample_type")) {
  if (col %in% colnames(metadata_test)) {
    metadata_test[[col]] <- sapply(
      metadata_test[[col]],
      function(x) as.character(x)[1]
    )
  }
}


message("Columns available:")
print(colnames(metadata_test))

message("\nTissue values in test samples:")
print(table(metadata_test$tissue_or_organ_of_origin, useNA = "ifany"))


message("Fetching clinical data for all CPTAC-3 cases...")

clinical_cptac <- GDCquery_clinic(
  project = "CPTAC-3",
  type = "clinical"
)

message(paste("Total cases in clinical data:", nrow(clinical_cptac)))

# Check columns
message("\nAvailable columns:")
print(colnames(clinical_cptac))

# Check tissue values
message("\nAll tissue_or_organ_of_origin values:")
print(table(clinical_cptac$tissue_or_organ_of_origin, useNA = "ifany"))


exact_tissue_sites_cptac <- c(
  "Tongue, NOS",
  "Cheek mucosa",
  "Floor of mouth, NOS",
  "Gum, NOS",
  "Overlapping lesion of lip, oral cavity and pharynx",
  "Lip, NOS"
)


# ── Fix duplicate column names first ──────────────────────────
colnames(clinical_cptac) <- make.unique(colnames(clinical_cptac))

# Now filter
filtered_clinical <- clinical_cptac %>%
  filter(tissue_or_organ_of_origin %in% exact_tissue_sites_cptac)

message(paste("Matching cases found:", nrow(filtered_clinical)))
message("\nTissue breakdown:")
print(table(filtered_clinical$tissue_or_organ_of_origin, useNA = "ifany"))

# Extract case barcodes
# submitter_id column — we will use first one 
target_barcodes <- filtered_clinical$submitter_id

message(paste("\nTarget barcodes:", length(target_barcodes)))
print(target_barcodes)

# ── STEP 3: Query only our 53 target cases ────────────────────
message("Querying RNA-seq for 53 target cases...")

query_cptac_targeted <- GDCquery(
  project = "CPTAC-3",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  experimental.strategy = "RNA-Seq",
  barcode = target_barcodes
)

# Check how many files found
results_targeted <- getResults(query_cptac_targeted)
message(paste("Files found for target cases:", nrow(results_targeted)))
message("\nSample type breakdown:")
print(table(results_targeted$sample_type, useNA = "ifany"))

# ── STEP 4: Download only these 53 cases ──────────────────────
message("\nDownloading targeted CPTAC-3 data...")
GDCdownload(
  query_cptac_targeted,
  method = "api",
  files.per.chunk = 5
)

# ── STEP 5: Prepare ───────────────────────────────────────────
message("Preparing data object...")
data_prepared_cptac <- GDCprepare(query_cptac_targeted)

# ── STEP 6: Extract metadata ──────────────────────────────────
message("Extracting metadata...")
metadata_cptac <- as.data.frame(colData(data_prepared_cptac))

# Fix list columns
for (col in c("tissue_or_organ_of_origin", "primary_site",
              "site_of_resection_or_biopsy", "sample_type")) {
  if (col %in% colnames(metadata_cptac)) {
    metadata_cptac[[col]] <- sapply(
      metadata_cptac[[col]],
      function(x) as.character(x)[1]
    )
  }
}

# ── STEP 7: Check distribution ────────────────────────────────
message("\nTissue breakdown:")
print(table(metadata_cptac$tissue_or_organ_of_origin, useNA = "ifany"))

message("\nSample type breakdown:")
print(table(metadata_cptac$sample_type, useNA = "ifany"))

message("\nTissue x Sample type:")
print(table(metadata_cptac$tissue_or_organ_of_origin,
            metadata_cptac$sample_type, useNA = "ifany"))

message("All available barcodes in results:")
print(head(results$cases, 20))
print(head(results[, c("cases", "sample_type")], 20))


message("\nChecking if C3N IDs are in results$cases:")
print(head(results$cases, 10))

# results$cases.submitter_id column check karo
message("\ncases.submitter_id column:")
print(head(results$cases.submitter_id, 10))


# ── Check exact format of barcodes in results table ───────────
message("Checking cases column format:")
print(head(results$cases, 10))

message("\nChecking cases.submitter_id column format:")
print(head(results$cases.submitter_id, 10))

# Check if any of our target C3N barcodes exist in results
message("\nChecking if C3N barcodes exist in results$cases.submitter_id:")
matched <- results %>%
  filter(cases.submitter_id %in% target_barcodes)

message(paste("Matched rows:", nrow(matched)))
print(head(matched[, c("cases", "cases.submitter_id", "sample_type")], 10))


# ── Fix duplicate barcodes before GDCprepare ──────────────────

# Check which C3N cases have multiple CPT barcodes
message("Checking duplicate cases:")
dup_check <- matched %>%
  group_by(cases.submitter_id) %>%
  summarise(
    n_files = n(),
    sample_types = paste(sample_type, collapse = " | "),
    cpt_barcodes = paste(cases, collapse = " | ")
  ) %>%
  arrange(desc(n_files))

print(dup_check)

# Keep only ONE file per case per sample type
# (Primary Tumor → keep one, Solid Tissue Normal → keep one)
matched_dedup <- matched %>%
  # Remove semicolon duplicates first
  filter(!grepl(";", cases)) %>%
  # Keep one per case per sample type
  group_by(cases.submitter_id, sample_type) %>%
  slice(1) %>%
  ungroup()

message(paste("\nFiles after deduplication:", nrow(matched_dedup)))
message("\nSample type breakdown after dedup:")
print(table(matched_dedup$sample_type, useNA = "ifany"))

# ── Re-query with deduplicated barcodes ───────────────────────
target_cpt_clean <- matched_dedup$cases

query_cptac_targeted <- GDCquery(
  project = "CPTAC-3",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  experimental.strategy = "RNA-Seq",
  barcode = target_cpt_clean
)

# ── Download ──────────────────────────────────────────────────
message("\nDownloading deduplicated data...")
GDCdownload(
  query_cptac_targeted,
  method = "api",
  files.per.chunk = 5
)

# ── Prepare ───────────────────────────────────────────────────
message("Preparing data object...")
data_prepared_cptac <- GDCprepare(query_cptac_targeted)

# ── Extract metadata ──────────────────────────────────────────
message("Extracting metadata...")
metadata_cptac <- as.data.frame(colData(data_prepared_cptac))

# Fix list columns
for (col in c("tissue_or_organ_of_origin", "primary_site",
              "site_of_resection_or_biopsy", "sample_type")) {
  if (col %in% colnames(metadata_cptac)) {
    metadata_cptac[[col]] <- sapply(
      metadata_cptac[[col]],
      function(x) as.character(x)[1]
    )
  }
}

# ── Check final distribution ──────────────────────────────────
message("\nTissue x Sample type:")
print(table(metadata_cptac$tissue_or_organ_of_origin,
            metadata_cptac$sample_type,
            useNA = "ifany"))

message(paste("\nTotal samples:", nrow(metadata_cptac)))

# ── Assign Condition + Site_Label + Primary_Site_Group ────────
metadata_cptac <- metadata_cptac %>%
  mutate(
    # Assign Condition based on sample type
    Condition = case_when(
      grepl("Solid Tissue Normal", sample_type) ~ "Normal",
      grepl("Primary Tumor",       sample_type) ~ "Tumor",
      TRUE                                      ~ "Other"
    ),
    Condition = as.factor(Condition),
    
    # Site label — exact value from tissue_or_organ_of_origin
    Site_Label = tissue_or_organ_of_origin,
    
    # Primary Site Group mapping
    Primary_Site_Group = case_when(
      Site_Label == "Tongue, NOS"
      ~ "Tongue",
      Site_Label == "Floor of mouth, NOS"
      ~ "Floor_of_Mouth",
      Site_Label == "Gum, NOS"
      ~ "Gum",
      Site_Label == "Cheek mucosa"
      ~ "Cheek_Mucosa",
      Site_Label == "Lip, NOS"
      ~ "Lip",
      Site_Label == "Overlapping lesion of lip, oral cavity and pharynx"
      ~ "Other_and_ill_defined",
      TRUE ~ "CHECK_THIS"   # safety net — should never trigger
    )
  )

# ── Validation ────────────────────────────────────────────────
message("\n=== SAMPLE DISTRIBUTION ===")
message("By Primary_Site_Group:")
print(table(metadata_cptac$Primary_Site_Group,
            metadata_cptac$Condition,
            useNA = "ifany"))

# Safety net check
check <- metadata_cptac %>% filter(Primary_Site_Group == "CHECK_THIS")
if (nrow(check) > 0) {
  message("WARNING — unmapped samples:")
  print(table(check$tissue_or_organ_of_origin))
} else {
  message("All samples correctly mapped — no sample lost.")
}

# ── Build raw count matrix ────────────────────────────────────
message("\nBuilding count matrix...")
raw_counts_cptac <- assays(data_prepared_cptac)[["unstranded"]]

# Keep only Tumor and Normal samples
metadata_cptac <- metadata_cptac %>%
  filter(Condition %in% c("Tumor", "Normal"))

# Extract columns matching our samples
cptac_counts <- raw_counts_cptac[,
                                 rownames(metadata_cptac),
                                 drop = FALSE]

# Remove Ensembl version numbers from gene IDs
rownames(cptac_counts) <- gsub("\\..*", "", rownames(cptac_counts))


# ── Filter protein coding genes only ──────────────────────────
message("Filtering protein coding genes...")

# Extract gene information from rowData
gene_info_cptac <- as.data.frame(rowData(data_prepared_cptac))

# Get protein coding gene IDs — remove version numbers to match
protein_coding_genes_cptac <- gene_info_cptac %>%
  filter(gene_type == "protein_coding") %>%
  rownames()

# Remove version numbers
protein_coding_genes_cptac <- gsub("\\..*", "",
                                   protein_coding_genes_cptac)

message(paste("Total protein coding genes:", 
              length(protein_coding_genes_cptac)))

# Filter count matrix
cptac_counts <- cptac_counts[
  rownames(cptac_counts) %in% protein_coding_genes_cptac, ]

message(paste("Matrix after filtering:",
              nrow(cptac_counts), "genes x",
              ncol(cptac_counts), "samples"))



# Reorder metadata to match matrix columns exactly
metadata_cptac <- metadata_cptac[
  match(colnames(cptac_counts), rownames(metadata_cptac)), ]

message(paste("\nFinal matrix:",
              nrow(cptac_counts), "genes x",
              ncol(cptac_counts), "samples"))
message(paste("Barcode validation:",
              all(colnames(cptac_counts) == rownames(metadata_cptac))))

# ── Save output files ─────────────────────────────────────────
output_dir <- "CPTAC-3_Oral_Matrices"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Metadata columns to save
meta_cols <- c("Condition", "Site_Label",
               "Primary_Site_Group",
               "tissue_or_organ_of_origin",
               "primary_site",
               "sample_type")

# Only keep columns that exist in metadata
meta_cols <- meta_cols[meta_cols %in% colnames(metadata_cptac)]

# ── Save ALL SITES combined ───────────────────────────────────
write.csv(
  cptac_counts,
  file.path(output_dir, "ALL_SITES_Raw_Counts.csv"),
  row.names = TRUE
)
write.csv(
  metadata_cptac %>% select(all_of(meta_cols)),
  file.path(output_dir, "ALL_SITES_Metadata.csv"),
  row.names = TRUE   # rownames = CPT barcodes
)
message("Saved: ALL_SITES combined")

# ── Save per site files ───────────────────────────────────────
unique_sites <- sort(unique(metadata_cptac$Primary_Site_Group))
unique_sites <- unique_sites[!is.na(unique_sites) & unique_sites != ""]

for (site in unique_sites) {
  
  site_meta <- metadata_cptac %>%
    filter(Primary_Site_Group == site)
  
  n_tumor  <- sum(site_meta$Condition == "Tumor",  na.rm = TRUE)
  n_normal <- sum(site_meta$Condition == "Normal", na.rm = TRUE)
  
  if (nrow(site_meta) < 1) {
    message(paste("Skipping:", site, "— 0 samples"))
    next
  }
  
  if (n_normal == 0) {
    message(paste("Note:", site, "— no normal samples"))
  }
  
  # Count matrix for this site
  site_counts <- cptac_counts[,
                              rownames(site_meta),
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
    site_meta %>% select(all_of(meta_cols)),
    file.path(output_dir, paste0(clean_name, "_Metadata.csv")),
    row.names = TRUE
  )
  
  message(paste0("Saved: ", site,
                 "  (Tumor=", n_tumor,
                 ", Normal=", n_normal,
                 ", Total=", nrow(site_meta), ")"))
}

message("\n=== ALL DONE ===")
message(paste("Files saved in:", output_dir))
message("\nFinal summary:")
print(table(metadata_cptac$Primary_Site_Group,
            metadata_cptac$Condition))

rowData(data_prepared)
print(colnames(results))

# Check first few rows
print(head(results, 2))