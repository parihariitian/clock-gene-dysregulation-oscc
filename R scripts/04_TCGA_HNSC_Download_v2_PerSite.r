
################################################################################################
## first set a directory to store the downloaded data using setwd()
##############################################################################################

library(TCGAbiolinks)
library(SummarizedExperiment)
library(tidyverse)

message("Querying TCGA-HNSC...")
query_hnsc <- GDCquery(
  project        = "TCGA-HNSC",
  data.category  = "Transcriptome Profiling",
  data.type      = "Gene Expression Quantification",
  workflow.type  = "STAR - Counts",
  sample.type    = c("Primary Tumor", "Solid Tissue Normal")
)

message("Downloading data (first time only — takes 10-15 min)...")
GDCdownload(query_hnsc, files.per.chunk = 40)

# ── STEP 1: Prepare data ───────────────────────────────────────
message("Preparing data object...")
data_prepared <- GDCprepare(query_hnsc)

# ── STEP 2: Extract metadata + fix list columns ───────────────
message("Extracting metadata...")
metadata_all <- as.data.frame(colData(data_prepared))

for (col in c("tissue_or_organ_of_origin", "primary_site",
              "site_of_resection_or_biopsy", "sample_type")) {
  if (col %in% colnames(metadata_all)) {
    metadata_all[[col]] <- sapply(
      metadata_all[[col]],
      function(x) as.character(x)[1]
      
    )
  }
  
}


# ── STEP 3: Exact tissue site values (corrected) ──────────────
exact_tissue_sites <- c(
  # Floor of Mouth
  "Anterior floor of mouth",
  "Floor of mouth, NOS",
  # Gum — NOTE: "Upper Gum" capital G as in actual data
  "Gum, NOS",
  "Upper Gum",
  # Tongue
  "Tongue, NOS",
  # Lip
  "Lip, NOS",
  # Mouth NOS
  "Mouth, NOS",
  # Cheek Mucosa
  "Cheek mucosa",
  # Palate
  "Hard palate",
  # Other and ill-defined sites
  "Overlapping lesion of lip, oral cavity and pharynx"
  #"Retromolar area"
)

# ── STEP 3b: Print sites being used ───────────────────────────
message("\n========================================")
message("GDC PORTAL tissue_or_organ_of_origin values used:")
message("----------------------------------------")
for (i in seq_along(exact_tissue_sites)) {
  message(paste0("  [", i, "] ", exact_tissue_sites[i]))
}
message("----------------------------------------")
message(paste("Total tissue sites selected:", length(exact_tissue_sites)))
message("\nPrimary_Site_Group mapping:")
message("  Tongue                    <- 'Tongue, NOS'")
message("  Floor_of_Mouth            <- 'Floor of mouth, NOS' + 'Anterior floor of mouth'")
message("  Gum                       <- 'Gum, NOS' + 'Upper Gum'")
message("  Palate                    <- 'Hard palate'")
message("  Cheek_Mucosa              <- 'Cheek mucosa'")
message("  Lip                       <- 'Lip, NOS'")
message("  Mouth_NOS                 <- 'Mouth, NOS'")
message("  Other_and_ill_defined     <- 'Overlapping lesion of lip, oral cavity and pharynx'")
message("                            <- 'Retromolar area'")
message("========================================\n")

# ── STEP 4: Filter samples ────────────────────────────────────
filtered_metadata <- metadata_all %>%
  filter(tissue_or_organ_of_origin %in% exact_tissue_sites)

message(paste("Samples found:", nrow(filtered_metadata)))

message("\nSite breakdown:")
print(table(filtered_metadata$tissue_or_organ_of_origin, useNA = "ifany"))

if (nrow(filtered_metadata) == 0) {
  stop("0 samples found. Check spelling.")
}

# ── STEP 5: Assign Condition + Site_Label + Primary_Site_Group ─
filtered_metadata1 <- filtered_metadata %>%
  mutate(
    Condition = ifelse(sample_type == "Primary Tumor",
                       "Tumor", "Normal"),
    Condition = as.factor(Condition),
    
    Site_Label = tissue_or_organ_of_origin,
    
    Primary_Site_Group = case_when(
      
      Site_Label == "Tongue, NOS"
      ~ "Tongue",
      
      Site_Label %in% c("Floor of mouth, NOS",
                        "Anterior floor of mouth")
      ~ "Floor_of_Mouth",
      
      Site_Label %in% c("Gum, NOS",
                        "Upper Gum")          # capital G — matches actual data
      ~ "Gum",
      
      Site_Label == "Hard palate"
      ~ "Palate",
      
      Site_Label == "Cheek mucosa"
      ~ "Cheek_Mucosa",
      
      Site_Label == "Lip, NOS"
      ~ "Lip",
      
      Site_Label == "Mouth, NOS"
      ~ "Mouth_NOS",
      
      Site_Label %in% c(
        "Overlapping lesion of lip, oral cavity and pharynx")
      ~ "Other_and_ill_defined",
      
      TRUE ~ "CHECK_THIS"   # safety net
    )
  )

# ── STEP 6: Validation ────────────────────────────────────────
message("\n=== SAMPLE DISTRIBUTION ===")
message("By Site_Label:")
print(table(filtered_metadata$Site_Label,
            filtered_metadata$Condition,
            useNA = "ifany"))

message("\nBy Primary_Site_Group:")
print(table(filtered_metadata$Primary_Site_Group,
            filtered_metadata$Condition,
            useNA = "ifany"))

message(paste("\nTotal samples:", nrow(filtered_metadata)))

# Safety net check
check <- filtered_metadata %>% filter(Primary_Site_Group == "CHECK_THIS")
if (nrow(check) > 0) {
  message("WARNING — unmapped samples:")
  print(table(check$tissue_or_organ_of_origin))
} else {
  message("✓ All samples correctly mapped — no sample lost.")
}

# ── STEP 7: Build raw count matrix ────────────────────────────
raw_counts_matrix <- assays(data_prepared)[["unstranded"]]

oscc_counts <- raw_counts_matrix[,
                                 filtered_metadata$barcode,
                                 drop = FALSE]

rownames(oscc_counts) <- gsub("\\..*", "", rownames(oscc_counts))


# ── Filter protein coding genes only ──────────────────────────
message("Filtering protein coding genes...")

# Extract gene information from rowData
gene_info <- as.data.frame(rowData(data_prepared))
print(gene_info)


# Get protein coding gene IDs — remove version numbers to match
protein_coding_genes <- gene_info %>%
  filter(gene_type == "protein_coding") %>%
  rownames()

# Remove version numbers from protein coding gene IDs
protein_coding_genes <- gsub("\\..*", "", protein_coding_genes)

message(paste("Total protein coding genes:", length(protein_coding_genes)))

# Filter count matrix — keep only protein coding genes
oscc_counts <- oscc_counts[
  rownames(oscc_counts) %in% protein_coding_genes, ]

message(paste("Matrix after filtering:",
              nrow(oscc_counts), "genes x",
              ncol(oscc_counts), "samples"))


filtered_metadata <- filtered_metadata[
  match(colnames(oscc_counts), filtered_metadata$barcode), ]

message(paste("\nFinal matrix:",
              nrow(oscc_counts), "genes x",
              ncol(oscc_counts), "samples"))
message(paste("Barcode validation:",
              all(colnames(oscc_counts) == filtered_metadata$barcode)))

# ── STEP 8: Save files ────────────────────────────────────────
output_dir <- "OSCC_Primary_Site5_Matrices"
if (!dir.exists(output_dir)) dir.create(output_dir)

meta_cols <- c("barcode", "Condition", "Site_Label",
               "Primary_Site_Group",
               "tissue_or_organ_of_origin",
               "primary_site",
               "sample_type")
head(meta_cols)

# 8a: ALL SITES combined
write.csv(
  oscc_counts,
  file.path(output_dir, "ALL_SITES_Raw_Counts.csv"),
  row.names = TRUE
)
write.csv(
  filtered_metadata %>% select(all_of(meta_cols)),
  file.path(output_dir, "ALL_SITES_Metadata.csv"),
  row.names = FALSE
)
message("Saved: ALL_SITES combined")

# 8b: Per site files
unique_sites <- sort(unique(filtered_metadata$Primary_Site_Group))

unique_sites <- unique_sites[!is.na(unique_sites) & unique_sites != ""]
unique_sites


for (site in unique_sites) {
  
  site_meta <- filtered_metadata %>%
    filter(Primary_Site_Group == site)
  
  print(head(site_meta))
  
  n_tumor  <- sum(site_meta$Condition == "Tumor",  na.rm = TRUE)
  n_normal <- sum(site_meta$Condition == "Normal", na.rm = TRUE)
  
  if (nrow(site_meta) < 1) {
    message(paste("Skipping:", site, "— 0 samples"))
    next
  }
  
  if (n_normal == 0) {
    message(paste("Note:", site, "— no normal samples"))
  }
  
  site_counts <- oscc_counts[, site_meta$barcode, drop = FALSE]
  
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
print(table(filtered_metadata$Primary_Site_Group,
            filtered_metadata$Condition))