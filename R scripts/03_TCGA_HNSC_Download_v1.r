library(TCGAbiolinks)
library(SummarizedExperiment)
library(tidyverse)

# -------------------------------------------------------------------------
# STEP 1: Query the Open-Access Raw Counts Data from TCGA-HNSC
# -------------------------------------------------------------------------
message("Querying TCGA-HNSC database...")
query_hnsc <- GDCquery(
  project = "TCGA-HNSC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts", # This retrieves raw, completely un-normalized counts
  sample.type = c("Primary Tumor", "Solid Tissue Normal") # Includes both tumor and normal samples
)

# Download the data files to your local working directory
message("Downloading data from GDC portal...")
GDCdownload(query_hnsc, files.per.chunk = 40)

# Prepare and load the data into your R environment
message("Preparing data object...")
data_prepared <- GDCprepare(query_hnsc)

# -------------------------------------------------------------------------
# STEP 2: Extract and Inspect Metadata Columns Safely
# -------------------------------------------------------------------------
# Pull out the full metadata table for all samples
metadata_all <- as.data.frame(colData(data_prepared))

# Define the exact target strings taken directly from image_f49233.png
primary_site_targets <- c(
  "Floor of mouth", "Gum", "Lip", 
  "Other and ill-defined sites in lip, oral cavity and pharynx", 
  "Other and unspecified parts of mouth", "Other and unspecified parts of tongue", "Palate"
)

tissue_origin_targets <- c(
  "Anterior floor of mouth", "Cheek mucosa", "Border of tongue", 
  "Lip, NOS", "Upper gum", "Floor of mouth, NOS", "Gum, NOS", 
  "Hard palate", "Lower gum", "Tongue, NOS", "Mouth, NOS", "Palate, NOS"
)

# Combine both lists into one master search array to prevent matching errors
all_oscc_keywords <- c(primary_site_targets, tissue_origin_targets)

# -------------------------------------------------------------------------
# STEP 3: Filter Samples Dynamically to Prevent '0 Results' Error
# -------------------------------------------------------------------------
# This logic checks multiple columns simultaneously to catch any format variation
filtered_metadata <- metadata_all %>%
  filter(
    primary_site %in% all_oscc_keywords |
      tissue_or_organ_of_origin %in% all_oscc_keywords |
      site_of_resection_or_biopsy %in% all_oscc_keywords
  )

# Sanity Check: If zero rows are found, print diagnostic values to help troubleshooting
if (nrow(filtered_metadata) == 0) {
  message("Warning: Direct match failed. Printing available values to check spelling:")
  print(head(unique(metadata_all$tissue_or_organ_of_origin)))
  stop("Process stopped because 0 OSCC samples matched your keywords.")
} else {
  message(paste("Success! Found", nrow(filtered_metadata), "samples matching your OSCC criteria."))
}

# -------------------------------------------------------------------------
# -------------------------------------------------------------------------
## -------------------------------------------------------------------------
# # STEP 4: Build the DESeq2 Condition / Metadata Matrix (Using Primary Site)
# # -------------------------------------------------------------------------
# # # PERFECT FIX: TCGAbiolinks ke nested data ko tod kar ek flat clean text vector banane ka tarika
# raw_sites <- filtered_metadata[["primary_site"]]
# flat_primary_sites <- sapply(raw_sites, function(x) x[1]) # Har ek row se exact single text nikalega
# 
# deseq_metadata <- filtered_metadata %>%
#   select(barcode, sample_type) %>%
#   rename(Sample_ID = barcode) %>%
#   mutate(
#     Primary_Site = as.character(flat_primary_sites), # 100% clean plain text array
#     Condition = ifelse(sample_type == "Primary Tumor", "Tumor", "Normal"),
#     Condition = as.factor(Condition)
#   )
# 
# print("Sample Distribution Breakdown:")
# print(table(deseq_metadata$Condition))
# 
# 
# # -------------------------------------------------------------------------
# # STEP 5: Extract the Raw Count Matrix
# # -------------------------------------------------------------------------
# raw_counts_matrix <- assays(data_prepared)[["unstranded"]]
# oscc_count_matrix <- raw_counts_matrix[, deseq_metadata$Sample_ID]
# rownames(oscc_count_matrix) <- gsub("\\..*", "", rownames(oscc_count_matrix))
# 
# if (all(colnames(oscc_count_matrix) == deseq_metadata$Sample_ID)) {
#   message("Validation Passed: Count matrix columns match metadata rows perfectly.")
# } else {
#   stop("Validation Failed: Sample ID mismatch between matrix and metadata.")
# }
# 
# 
# # -------------------------------------------------------------------------
# # STEP 6: Loop Through Each Primary Site and Extract Separate Matrices
# # -------------------------------------------------------------------------
# output_dir <- "OSCC_Primary_Site_Matrices"
# if (!dir.exists(output_dir)) {
#   dir.create(output_dir)
# }
# 
# # Ab yahan unique_primary_sites bilkul sahi se 13 alag-alag rows banayega
# unique_primary_sites <- unique(deseq_metadata$Primary_Site)
# 
# if (length(unique_primary_sites) == 0 || all(is.na(unique_primary_sites))) {
#   message("No unique primary sites found.")
# } else {
#   for (site in unique_primary_sites) {
# 
#     if (is.na(site) || site == "") next
# 
#     # Ab console par ek single name aayega, jaise: Processing Primary Site: Lip
#     message(paste0("Processing Primary Site: ", site))
# 
#     # Filter metadata for the current primary site
#     site_metadata <- deseq_metadata %>%
#       filter(Primary_Site == site)
# 
#     if (nrow(site_metadata) == 0) next
# 
#     # Filter count matrix for samples from the current primary site
#     site_count_matrix <- oscc_count_matrix[, site_metadata$Sample_ID, drop = FALSE]
# 
#     # Rename columns to Sample_ID_Condition
#     colnames(site_count_matrix) <- paste(site_metadata$Sample_ID, site_metadata$Condition, sep = "_")
# 
#     # Clean site name for safe short filenames
#     clean_site_name <- gsub("[^[:alnum:]]", "_", site)
#     clean_site_name <- gsub("__+", "_", clean_site_name)
#     clean_site_name <- trimws(clean_site_name, which = "both", whitespace = "_")
# 
#     # Define output paths
#     matrix_filename <- file.path(output_dir, paste0(clean_site_name, "_Raw_Counts_Matrix.csv"))
#     metadata_filename <- file.path(output_dir, paste0(clean_site_name, "_DESeq2_Metadata.csv"))
# 
#     # Save files safely
#     write.csv(site_count_matrix, matrix_filename, row.names = TRUE)
#     write.csv(site_metadata, metadata_filename, row.names = FALSE)
# 
#     message(paste0("--> Saved: ", matrix_filename, " and ", metadata_filename))
#   }
# }
# 
# message("\nProcess complete! All individual primary site files are saved successfully.")




 

# -------------------------------------------------------------------------
# STEP 4: Build the DESeq2 Condition / Metadata Matrix (Using Primary Site)
# -------------------------------------------------------------------------
# PERFECT ROW-BY-ROW FIX: Har row ke andar ki list ko perfect plain text vector mein badalna
flat_primary_sites <- c()
for(i in 1:nrow(filtered_metadata)) {
  # unlist karke exact usi row ka text nikalenge aur character vector mein add karenge
  flat_primary_sites[i] <- as.character(unlist(filtered_metadata$primary_site[i]))[1]
}

deseq_metadata <- filtered_metadata %>%
  select(barcode, sample_type) %>%
  rename(Sample_ID = barcode) %>%
  mutate(
    Primary_Site = flat_primary_sites, # 100% clean alag-alag text names
    Condition = ifelse(sample_type == "Primary Tumor", "Tumor", "Normal"),
    Condition = as.factor(Condition)
  )

# Check distribution to verify numbers
print("Sample Distribution Breakdown:")
print(table(deseq_metadata$Condition))


# -------------------------------------------------------------------------
# STEP 5: Extract the Raw Count Matrix
# -------------------------------------------------------------------------
raw_counts_matrix <- assays(data_prepared)[["unstranded"]]
oscc_count_matrix <- raw_counts_matrix[, deseq_metadata$Sample_ID]
rownames(oscc_count_matrix) <- gsub("\\..*", "", rownames(oscc_count_matrix))

if (all(colnames(oscc_count_matrix) == deseq_metadata$Sample_ID)) {
  message("Validation Passed: Count matrix columns match metadata rows perfectly.")
} else {
  stop("Validation Failed: Sample ID mismatch between matrix and metadata.")
}


# -------------------------------------------------------------------------
# STEP 6: Loop Through Each Primary Site and Extract Separate Matrices
# -------------------------------------------------------------------------
output_dir <- "OSCC_Primary_Site_Matrices"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# Ab yahan unique_primary_sites mein aapko saari unique sites (Lip, Tonsil, Gum, Palate, etc.) milengi
unique_primary_sites <- unique(deseq_metadata$Primary_Site)

if (length(unique_primary_sites) == 0 || all(is.na(unique_primary_sites))) {
  message("No unique primary sites found.")
} else {
  for (site in unique_primary_sites) {

    if (is.na(site) || site == "") next

    message(paste0("Processing Primary Site: ", site))

    # Filter metadata for the current primary site
    site_metadata <- deseq_metadata %>%
      filter(Primary_Site == site)

    if (nrow(site_metadata) == 0) next

    # Filter count matrix for samples from the current primary site
    site_count_matrix <- oscc_count_matrix[, site_metadata$Sample_ID, drop = FALSE]

    # Rename columns to Sample_ID_Condition
    colnames(site_count_matrix) <- paste(site_metadata$Sample_ID, site_metadata$Condition, sep = "_")

    # Clean site name for safe short filenames
    clean_site_name <- gsub("[^[:alnum:]]", "_", site)
    clean_site_name <- gsub("__+", "_", clean_site_name)
    clean_site_name <- trimws(clean_site_name, which = "both", whitespace = "_")

    # Define output paths
    matrix_filename <- file.path(output_dir, paste0(clean_site_name, "_Raw_Counts_Matrix.csv"))
    metadata_filename <- file.path(output_dir, paste0(clean_site_name, "_DESeq2_Metadata.csv"))

    # Save files safely
    write.csv(site_count_matrix, matrix_filename, row.names = TRUE)
    write.csv(site_metadata, metadata_filename, row.names = FALSE)

    message(paste0("--> Saved: ", matrix_filename, " and ", metadata_filename))
  }
}

message("\nProcess complete! All individual primary site files are saved successfully.")


























# -------------------------------------------------------------------------
# STEP 6: Save Output Files for Direct DESeq2 Input
# -------------------------------------------------------------------------
write.csv(oscc_count_matrix, "OSCC_Raw_Counts_Matrix.csv", row.names = TRUE)
write.csv(deseq_metadata, "OSCC_DESeq2_Metadata.csv", row.names = FALSE)

message("Process complete! Raw count matrix and metadata CSV files are saved and ready.")

tcga_normals <- metadata_all %>% filter(sample_type == "Solid Tissue Normal")

# 2. Print how many normal samples exist and where they belong
print(paste("Total normal samples in TCGA-HNSC:", nrow(tcga_normals)))
table(tcga_normals$tissue_or_organ_of_origin)




library(TCGAbiolinks)
library(SummarizedExperiment)
library(tidyverse)

# -------------------------------------------------------------------------
# STEP 1: Query and Download the Open-Access Raw Counts from TCGA-HNSC
# -------------------------------------------------------------------------
message("Querying TCGA-HNSC database...")
query_hnsc <- GDCquery(
  project = "TCGA-HNSC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts", # Retrieves raw, un-normalized counts for DESeq2
  sample.type = c("Primary Tumor", "Solid Tissue Normal") # Grabs both groups
)

# Download in smaller chunks to avoid internet timeout or corruption errors
message("Downloading data from GDC portal...")
GDCdownload(query_hnsc, files.per.chunk = 40)

# Load the data into your R session
message("Preparing data object...")
data_prepared <- GDCprepare(query_hnsc)

# -------------------------------------------------------------------------
# STEP 2: Extract the Full Metadata Table
# -------------------------------------------------------------------------
metadata_all <- as.data.frame(colData(data_prepared))

# -------------------------------------------------------------------------
# STEP 3: Filter Samples Using Pattern Matching (Fixes the Comma/NOS issue)
# -------------------------------------------------------------------------
# This pattern matches any oral site even if it has commas or "NOS" attached to it
search_pattern <- "tongue|mouth|floor of mouth|gum|lip|palate|mucosa|cheek"

filtered_metadata <- metadata_all %>%
  filter(
    grepl(search_pattern, primary_site, ignore.case = TRUE) |
      grepl(search_pattern, tissue_or_organ_of_origin, ignore.case = TRUE) |
      grepl(search_pattern, site_of_resection_or_biopsy, ignore.case = TRUE)
  ) %>%
  # Remove non-oral sites that showed up in the raw data (like Larynx and Vulva)
  filter(!grepl("larynx|vulva", tissue_or_organ_of_origin, ignore.case = TRUE))

# Check if the filtering worked
message(paste("Success! Found", nrow(filtered_metadata), "total OSCC samples."))

# -------------------------------------------------------------------------
# STEP 4: Build the DESeq2 Condition / Metadata Matrix
# -------------------------------------------------------------------------
# Prepare the clean mapping table for DESeq2 design
deseq_metadata <- filtered_metadata %>%
  select(barcode, sample_type, tissue_or_organ_of_origin) %>%
  rename(
    Sample_ID = barcode,
    Specific_Site = tissue_or_organ_of_origin
  ) %>%
  mutate(
    Condition = ifelse(sample_type == "Primary Tumor", "Tumor", "Normal"),
    Condition = as.factor(Condition) # Converts to a factor variable for DESeq2
  )

# Display the new sample distribution breakdown on your screen
print("Updated Sample Distribution Breakdown:")
print(table(deseq_metadata$Condition))

# -------------------------------------------------------------------------
# STEP 5: Extract the Raw Count Matrix
# -------------------------------------------------------------------------
# Extract the raw unstranded sequencing counts matrix
raw_counts_matrix <- assays(data_prepared)[["unstranded"]]

# Subset columns to keep only the filtered oral tumor and normal samples
oscc_count_matrix <- raw_counts_matrix[, deseq_metadata$Sample_ID]

# Clean up Ensembl IDs by removing the version numbers (.1, .2, etc.)
rownames(oscc_count_matrix) <- gsub("\\..*", "", rownames(oscc_count_matrix))

# Verification: Confirm everything aligns perfectly before saving
if (all(colnames(oscc_count_matrix) == deseq_metadata$Sample_ID)) {
  message("Validation Passed: Count matrix columns match metadata rows perfectly.")
} else {
  stop("Validation Failed: Sample ID mismatch between matrix and metadata.")
}

# -------------------------------------------------------------------------
# STEP 6: Save Output Files for Direct DESeq2 Input
# -------------------------------------------------------------------------
write.csv(oscc_count_matrix, "OSCC_Raw_Counts_Matrix.csv", row.names = TRUE)
write.csv(deseq_metadata, "OSCC_DESeq2_Metadata.csv", row.names = FALSE)

message("Process complete! Raw count matrix and metadata CSV files are saved and ready.")









library(TCGAbiolinks)
library(SummarizedExperiment)
library(tidyverse)

# -------------------------------------------------------------------------
# STEP 1: Query the Open-Access Raw Counts Data from TCGA-HNSC
# -------------------------------------------------------------------------
message("Querying TCGA-HNSC database...")
query_hnsc <- GDCquery(
  project = "TCGA-HNSC",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts", # This retrieves raw, completely un-normalized counts
  sample.type = c("Primary Tumor", "Solid Tissue Normal") # Includes both tumor and normal samples
)

# Download the data files to your local working directory
message("Downloading data from GDC portal...")
GDCdownload(query_hnsc, files.per.chunk = 40)

# Prepare and load the data into your R environment
message("Preparing data object...")
data_prepared <- GDCprepare(query_hnsc)

# -------------------------------------------------------------------------
# STEP 2: Extract and Inspect Metadata Columns Safely
# -------------------------------------------------------------------------
# Pull out the full metadata table for all samples
metadata_all <- as.data.frame(colData(data_prepared))

# UPDATED: These exact target strings now perfectly match the checked items in image_684f72.png
primary_site_targets <- c(
  "floor of mouth", 
  "gum", 
  "lip", 
  "other and ill-defined sites in lip, oral cavity and pharynx", 
  "other and unspecified parts of mouth", 
  "palate",
  "other and unspecified parts of tongue" # Added to match the 128 cases selected in your image
)

# These exact strings match your Tissue or Organ of Origin checkboxes across all images
tissue_origin_targets <- c(
  "anterior floor of mouth", "cheek mucosa", "border of tongue", 
  "lip, nos", "upper gum", "floor of mouth, nos", "gum, nos", 
  "hard palate", "lower gum", "tongue, nos", "mouth, nos", "palate, nos"
)

# Combine both lists into one master search array to prevent matching errors
all_oscc_keywords <- c(primary_site_targets, tissue_origin_targets)

# -------------------------------------------------------------------------
# STEP 3: Filter Samples Dynamically to Prevent '0 Results' Error
# -------------------------------------------------------------------------
# This logic checks multiple columns simultaneously to catch any format variation
filtered_metadata <- metadata_all %>%
  filter(
    primary_site %in% all_oscc_keywords |
      tissue_or_organ_of_origin %in% all_oscc_keywords |
      site_of_resection_or_biopsy %in% all_oscc_keywords
  )

# Sanity Check: If zero rows are found, print diagnostic values to help troubleshooting
if (nrow(filtered_metadata) == 0) {
  message("Warning: Direct match failed. Printing available values to check spelling:")
  print(head(unique(metadata_all$tissue_or_organ_of_origin)))
  stop("Process stopped because 0 OSCC samples matched your keywords.")
} else {
  message(paste("Success! Found", nrow(filtered_metadata), "samples matching your OSCC criteria."))
}

# -------------------------------------------------------------------------
# STEP 4: Build the DESeq2 Condition / Metadata Matrix
# -------------------------------------------------------------------------
# Format sample conditions strictly into 'Tumor' and 'Normal' groups
deseq_metadata <- filtered_metadata %>%
  select(barcode, sample_type, tissue_or_organ_of_origin) %>%
  rename(
    Sample_ID = barcode,
    Specific_Site = tissue_or_organ_of_origin
  ) %>%
  mutate(
    Condition = ifelse(sample_type == "Primary Tumor", "Tumor", "Normal"),
    Condition = as.factor(Condition) # DESeq2 requires categorical variables as factors
  )

# Show the sample breakdown on screen
print("Sample Distribution Breakdown:")
print(table(deseq_metadata$Condition))

# -------------------------------------------------------------------------
# STEP 5: Extract the Raw Count Matrix
# -------------------------------------------------------------------------
# Pull out the unstranded raw read counts assay matrix
raw_counts_matrix <- assays(data_prepared)[["unstranded"]]

# Sub-select only the columns (samples) that passed our custom OSCC filter
oscc_count_matrix <- raw_counts_matrix[, deseq_metadata$Sample_ID]

# Strip the decimal values from Ensembl gene IDs to make them clean (e.g., ENSG000001 -> ENSG000001)
rownames(oscc_count_matrix) <- gsub("\\..*", "", rownames(oscc_count_matrix))

# Final Verification: Check if matrix columns match the metadata rows perfectly
if (all(colnames(oscc_count_matrix) == deseq_metadata$Sample_ID)) {
  message("Validation Passed: Count matrix columns match metadata rows perfectly.")
} else {
  stop("Validation Failed: Sample ID mismatch between matrix and metadata.")
}

# -------------------------------------------------------------------------
# STEP 6: Save Output Files for Each Primary Site with Descriptive Column Names
# -------------------------------------------------------------------------

# Create a directory to store site-specific matrices if it doesn't exist
output_dir <- "OSCC_Site_Specific_Matrices"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

unique_sites <- unique(deseq_metadata$Specific_Site)

if (length(unique_sites) == 0) {
  message("No unique specific sites found to create separate matrices.")
} else {
  for (site in unique_sites) {
    message(paste0("Processing site: ", site))
    
    # Filter metadata for the current site
    site_metadata <- deseq_metadata %>%
      filter(Specific_Site == site)
    
    # Filter count matrix for samples from the current site
    site_count_matrix <- oscc_count_matrix[, site_metadata$Sample_ID]
    
    # Create descriptive column names: Sample_ID_Condition
    colnames(site_count_matrix) <- paste(site_metadata$Sample_ID, site_metadata$Condition, sep = "_")
    
    # Clean site name for filename (replace spaces and special characters)
    clean_site_name <- gsub("[^[:alnum:]]", "_", site)
    clean_site_name <- gsub("__+", "_", clean_site_name) # Replace multiple underscores with single
    clean_site_name <- trimws(clean_site_name, which = "both", whitespace = "_") # Trim leading/trailing underscores
    
    # Define output filenames
    matrix_filename <- file.path(output_dir, paste0(clean_site_name, "_Raw_Counts_Matrix.csv"))
    metadata_filename <- file.path(output_dir, paste0(clean_site_name, "_DESeq2_Metadata.csv"))
    
    # Save the site-specific count matrix and metadata
    write.csv(site_count_matrix, matrix_filename, row.names = TRUE)
    write.csv(site_metadata, metadata_filename, row.names = FALSE)
    
    message(paste0("Saved ", matrix_filename, " and ", metadata_filename))
  }
}

message("Process complete! Site-specific raw count matrices and metadata CSV files are saved.")