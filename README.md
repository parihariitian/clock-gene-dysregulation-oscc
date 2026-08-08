# Investigating Circadian Clock Dysregulation in Oral Squamous Cell Carcinoma (OSCC)

A comprehensive transcriptomic analysis pipeline integrating **TCGA-HNSC**, **CPTAC-3**, **GTEx**, and **GEO** datasets to study circadian clock gene dysregulation in Oral Squamous Cell Carcinoma across multiple oral cavity sites.

---

## 📋 Table of Contents

1. [Project Overview](#project-overview)
2. [Datasets Used](#datasets-used)
3. [Project Structure](#project-structure)
4. [Pipeline Workflow](#pipeline-workflow)
   - [Phase 1: Data Acquisition](#phase-1-data-acquisition)
   - [Phase 2: Data Processing & Quality Control](#phase-2-data-processing--quality-control)
   - [Phase 3: Differential Expression Analysis (DESeq2)](#phase-3-differential-expression-analysis-deseq2)
   - [Phase 4: Visualization & Interpretation](#phase-4-visualization--interpretation)
5. [Gene Filtering Strategy](#gene-filtering-strategy)
6. [Circadian Clock Genes Analyzed](#circadian-clock-genes-analyzed)
7. [Oral Cavity Sites Analyzed](#oral-cavity-sites-analyzed)
8. [Results Summary](#results-summary)
9. [Reproducing the Analysis](#reproducing-the-analysis)
10. [Requirements](#requirements)
11. [Project Size](#project-size)
12. [License](#license)
13. [Author](#author)

---

## Project Overview

Oral Squamous Cell Carcinoma (OSCC) is the most common malignancy of the oral cavity, accounting for over 90% of oral cancers. This project investigates the **dysregulation of circadian clock genes** in OSCC by analyzing RNA-seq data from multiple independent cohorts.

**Key Research Questions:**
- Are circadian clock genes (CLOCK, BMAL1, PER1/2, CRY1/2, NR1D1, etc.) differentially expressed in OSCC tumor vs normal tissue?
- Do expression patterns vary across different oral cavity subsites (tongue, floor of mouth, gum, etc.)?
- Are the findings consistent across independent datasets (TCGA, CPTAC-3, GEO)?

**Normal Reference Strategy:**
- **Sites with own normal samples** (≥2): Floor_of_Mouth, Other_and_ill_defined → used site-matched normal
- **Sites with 0-1 normal samples**: Cheek_Mucosa, Gum, Lip, Palate, Mouth_NOS → used **Pan-Oral Normal** (pooled 29 normal samples from all sites)
- **GTEx Salivary Gland** → used as independent healthy oral tissue baseline

---

## Datasets Used

| Dataset | Source | Samples | Description |
|---------|--------|---------|-------------|
| **TCGA-HNSC** | [GDC Portal](https://portal.gdc.cancer.gov/) | ~564 samples | Head and Neck Squamous Cell Carcinoma — primary OSCC cases across multiple oral sites |
| **CPTAC-3** | [GDC Portal](https://portal.gdc.cancer.gov/) | ~53 OSCC-relevant cases | Clinical Proteomic Tumor Analysis Consortium — RNA-seq validation cohort |
| **GTEx Salivary Gland** | [recount3](https://rna.recount.bio/) | 178 samples | Healthy normal salivary gland tissue — normal baseline |
| **GSE184616** | [GEO](https://www.ncbi.nlm.nih.gov/geo/) | 27 tumor + 27 paired normal | Tongue, Floor of Mouth, Gum, Palate — OSCC RNA-seq |
| **GSE186775** | [GEO](https://www.ncbi.nlm.nih.gov/geo/) | 5 tumor + 5 matched normal | Early-stage oral cavity OSCC |

---

## Project Structure

The actual organization of the project directory is as follows:

```
SRIP_internship_project/
│
├── gene_id_symbol_map.csv           # Ensembl ID → Gene Symbol mapping (14,064 genes)
├── Global datasets OSCC.xlsx        # Details of global datasets for OSCC
├── README.md                        # Project documentation (this file)
│
├── R scripts/                       # Core R analysis scripts (01-14)
│   ├── 01_TCGA_Query_Projects.r     # Query and explore TCGA/GTEx datasets
│   ├── 02_GTEx_Download.r           # Download & process GTEx Salivary Gland baseline
│   ├── 03_TCGA_HNSC_Download_v1.r   # Initial TCGA-HNSC query and raw counts download
│   ├── 04_TCGA_HNSC_Download_v2_PerSite.r # Refined TCGA download with primary site filtering
│   ├── 05_CPTAC3_Download.r         # CPTAC-3 oral cavity cases query and download
│   ├── 06_GEO_GSE_Download.r        # Download GEO datasets (GSE184616, GSE186775)
│   ├── 07_TCGA_QC_Pipeline.r        # Full QC pipeline (library size, PCA, correlation heatmaps)
│   ├── 08_DESeq2_Tongue_Template.r  # Differential expression analysis template for Tongue
│   ├── 10_CPTAC3_QC_DESeq2_Tongue.r # QC and DESeq2/EdgeR differential expression on CPTAC-3 Tongue data
│   ├── 11_TCGA_DESeq2_AllSites_WithVolcano.r # TCGA-HNSC All-sites DESeq2 and Volcano visualization
│   ├── 12_Volcano_CircadianGenes_ACTB_Labeling.r # Generate publication-quality volcano plots
│   ├── 13_GEO_QC_DatasetInspection.r # Unified QC + DESeq2 pipeline for GEO validation cohorts
│   ├── 14_TCGA_DESeq2_PerSite_BalancedNormal.r # Per-site DESeq2 analysis using Pan-Oral Normal strategy
│   └── this file is just example file don't use it.r # Example script (not used in analysis)
│
├── scripts_for_creating a csv_ for Clinical and Biospecimen data from GDC portal/ # Python scripts
│   ├── clinical.py                  # Processes clinical TSV → Excel with multiple sheets
│   ├── biospecimen.py               # Processes biospecimen TSV → Excel sheets
│   ├── clinical_cptac.py            # Same as above for CPTAC-3 clinical data
│   ├── biospecimen_cptac.py         # Same as above for CPTAC-3 biospecimen data
│   ├── tcga_plot.py                 # Generates 12 publication-quality clinical demographic plots
│   └── TCGA_HNSC_Separate_Plots.py  # Generates additional TCGA-HNSC specific plots
│
├── Raw_count_matrix/                # Raw and processed count matrices
│   ├── .Rprofile                    # R profile for package environment
│   ├── renv.lock                    # renv lockfile for package version tracking
│   ├── renv/                        # renv package library directories
│   │
│   ├── RAW count matrix/            # Raw imported count matrices
│   │   ├── TCGA_Primary_Site_Matrices/ # Raw TCGA counts/metadata by site (Tongue, Lip, Gum, etc.)
│   │   ├── CPTAC-3_Oral_Matrices/   # Raw CPTAC-3 oral cavity count matrices
│   │   ├── GSE184616_Matrices/      # Raw GEO GSE184616 count matrices
│   │   ├── GSE186775_Matrices/      # Raw GEO GSE186775 count matrices
│   │   ├── GTEx_Salivary_Gland/     # Raw GTEx salivary gland count matrices
│   │   └── Metastatic_Sample_Removed/ # Separated metastatic sample counts/metadata
│   │
│   └── count_matrix_after filtered/ # Filtered count matrices (post Custom 6-rule filtering)
│       ├── TCGA_Custom_Filtered_Matrices/ # Custom 6-rule filtered TCGA counts/metadata
│       ├── CPTAC3_Filtered_Matrices_all_sites/ # CPTAC-3 filtered matrices (All sites + site-specific)
│       │   ├── CPTAC3_Filtered_ALL_SITES_Metadata.csv
│       │   ├── CPTAC3_Filtered_ALL_SITES_Raw_Counts.csv
│       │   └── by_site/              # Site-specific filtered CPTAC-3 matrices
│       ├── GSE184616_QC_Filtered_Metadata.csv
│       ├── GSE184616_QC_Filtered_Raw_Counts.csv
│       ├── GSE186775_QC_Filtered_Metadata.csv
│       └── GSE186775_QC_Filtered_Raw_Counts.csv
│
├── DESeq2 results/                  # Differential expression analysis results
│   ├── Volcano_TCGA_Tongue_Labeled.png
│   ├── Volcano_TCGA_AllSites_Labeled.png
│   ├── Volcano_CPTAC3_Tongue_Labeled.png
│   ├── Volcano_CPTAC3_AllSites_Labeled.png
│   │
│   ├── TCGA-HNSC/                   # TCGA DESeq2 results by site
│   │   ├── DESeq2_Results_AllSites/
│   │   ├── DESeq2_Results_Tongue/
│   │   ├── DESeq2_Results_FloorofMouth/
│   │   ├── DESeq2_Results_Gum/
│   │   ├── DESeq2_Results_Lip/
│   │   ├── DESeq2_Results_Palate/
│   │   ├── DESeq2_Results_CheekMucosa/
│   │   ├── DESeq2_Results_MouthNOS/
│   │   └── DESeq2_Results_Otherandilldefined/
│   │
│   └── CPTAC-3/                     # CPTAC-3 DESeq2 results
│       ├── CPTAC3-DEseq2_ALL-sites/
│       ├── CPTAC_each_sites_results/
│       └── DESeq2_Results_CPTAC3_tongue/
│
├── GEO-Results/                     # GEO dataset differential expression and QC results
│   ├── GSE184616_DESeq2_Results/
│   ├── GSE184616_QC_Results/
│   ├── GSE186775_DESeq2_Results/
│   └── GSE186775_QC_Results/
│
├── QC_plot/                         # Quality control analysis plots
│   ├── QC_Library_Size_TCGA.png     # Library size check
│   ├── QC_Gene_Filtering_TCGA.png   # Gene filtering comparison plot
│   ├── QC_Custom_Gene_Filtering_Final_TCGA.png # Visual summary of 6-rule custom filtering
│   ├── QC_PCA_TCGA.png              # Raw TCGA PCA plot
│   ├── QC_PCA_TCGA_Filtered.png     # Post-filtering TCGA PCA plot
│   ├── QC_PCA_Custom_Filtered_TCGA.png # Post-custom-filtering TCGA PCA plot
│   ├── QC_PCA_Batch_Fixed_TCGA.png  # Batch-corrected TCGA PCA plot
│   ├── QC_Correlation_Heatmap_filterByExpr_TCGA.png # Sample correlation under filterByExpr
│   ├── QC_Correlation_Heatmap_Custom_TCGA_v2.png # Sample correlation under custom filtering
│   └── CPTAC-QC/                    # CPTAC-3 QC plots (Library size, PCA, Heatmap)
│
├── TCGA_Plots/                      # Clinical and demographic plots (Python-generated)
│   ├── 01_cases_per_primary_site.png to 12_ajcc_stage_by_gender.png
│   ├── GTEx_clock_genes_salivary.png
│   ├── TCGA_HNSC_Biospecimen_Tissue_Type_Distribution.png
│   └── ... (additional demographic visualizations)
│
├── TCGA-HNSC 250 cases/             # Balanced analysis of 250 HNSC cases
│   ├── TCGA_HNSC_Clinical_Data_New.xlsx
│   ├── TCGA_HNSC_Biospecimen_Data_New.xlsx
│   ├── clinical.cohort.2026-05-27/  # Raw clinical download
│   └── biospecimen.cohort.2026-05-27/ # Raw biospecimen download
│
├── TCGA-CPTAC3/                     # CPTAC-3 cohort clinical and biospecimen data
│   ├── CPTAC3_Clinical_Data.xlsx
│   ├── CPTAC3_Biospecimen_Data.xlsx
│   ├── clinical.cohort.2026-05-21/  # Raw clinical download
│   └── biospecimen.cohort.2026-05-21/ # Raw biospecimen download
│
├── Reports & research paper/        # Project proposal, mid-term, and pre-final reports
│   ├── SRIP2026_Research-Proposal_Sanjay_Parihar.docx
│   ├── Mid-Term_Report_Investigating_Circadian_Clock_Dysregulation_in_OSCC.docx
│   ├── complete_mid_term_report.pdf
│   ├── Pre-Final Report.pdf
│   └── ... (supporting scientific literature)
│
├── Presentation/                    # Project presentation slides
│   └── Presentation.pptx
│
└── see this/                        # Auxiliary validation and summary outputs
    ├── Custom_Filtering_Removed_Genes_Raw_Counts.csv
    ├── Custom_Filtering_Removed_Genes_Sample_Metadata.csv
    ├── Custom_Filtering_Removed_Genes_Summary.csv
    ├── Custom_Gene_Filtering_Final_Summary.csv
    ├── DESeq2_AllSites_SummaryTable.csv
    ├── GAPDH_BarChart_Tongue.png
    ├── GAPDH_Combined_Tongue.png
    ├── GAPDH_DensityPlot_Tongue.png
    ├── GAPDH_Expression_Tongue.png
    ├── GAPDH_Expression_Tongue_RawData.csv
    ├── GAPDH_Tongue_Data_With_Alias.csv
    └── Removed_Type1_Zero_Genes.csv
```

---

## Pipeline Workflow

### Phase 1: Data Acquisition

#### 1.1 TCGA-HNSC Query & Download (`R scripts/01_TCGA_Query_Projects.r`)

Initial exploration of TCGA projects using **recount3** (Bioconductor package) to identify available datasets and filter for HNSC (Head and Neck Squamous Cell Carcinoma).

#### 1.2 TCGA-HNSC GDC Download — Version 1 (`R scripts/03_TCGA_HNSC_Download_v1.r`)

Uses **TCGAbiolinks** to query and download raw STAR-Counts from GDC portal:
- Downloads primary tumor and solid tissue normal samples
- Filters for oral cavity sites using keyword matching
- Saves per-site raw count matrices and metadata
- Creates matrices in `Raw_count_matrix/RAW count matrix/TCGA_Primary_Site_Matrices/`

> **Note:** This script evolved through multiple iterations to handle TCGA metadata quirks — especially list-columns stored in `tissue_or_organ_of_origin`, `primary_site`, and `sample_type` columns that required explicit unlisting.

#### 1.3 TCGA-HNSC Per-Site Download — Version 2 (`R scripts/04_TCGA_HNSC_Download_v2_PerSite.r`)

Refined version with:
- Explicit list-column fixing (`sapply` conversion)
- Comprehensive diagnostic output of all site values
- Exact tissue site matching from GDC portal
- Protein-coding gene filtering using `rowData()` gene type information
- Saves to `Raw_count_matrix/RAW count matrix/TCGA_Primary_Site_Matrices/` (final version with 8 site groups)
- Better `Primary_Site_Group` mapping (see explanation below for exact logic)

#### Understanding the Site Mapping Code

The site mapping block in this script does **three things** to prepare TCGA metadata for DESeq2:

```r
filtered_metadata <- filtered_metadata %>%
  mutate(
    Condition = ifelse(sample_type == "Primary Tumor", "Tumor", "Normal"),
    Condition = as.factor(Condition),
    
    Site_Label = tissue_or_organ_of_origin,
    
    Primary_Site_Group = case_when(
      Site_Label == "Tongue, NOS"                         ~ "Tongue",
      Site_Label %in% c("Floor of mouth, NOS",
                        "Anterior floor of mouth")        ~ "Floor_of_Mouth",
      Site_Label %in% c("Gum, NOS", "Upper Gum")          ~ "Gum",
      Site_Label == "Hard palate"                         ~ "Palate",
      Site_Label == "Cheek mucosa"                        ~ "Cheek_Mucosa",
      Site_Label == "Lip, NOS"                            ~ "Lip",
      Site_Label == "Mouth, NOS"                          ~ "Mouth_NOS",
      Site_Label %in% c("Overlapping lesion of lip, oral cavity and pharynx")
                                                           ~ "Other_and_ill_defined",
      TRUE                                                 ~ "CHECK_THIS"
    )
  )
```

**1. Condition** — Converts TCGA's `sample_type` (e.g., "Primary Tumor", "Solid Tissue Normal") into a clean `Tumor` / `Normal` factor for DESeq2.

**2. Site_Label** — Preserves the **exact TCGA anatomical site name** from `tissue_or_organ_of_origin` (e.g., "Tongue, NOS", "Upper Gum", "Cheek mucosa").

**3. Primary_Site_Group** — Maps 11+ specific TCGA tissue labels into **8 broad analysis groups** using `case_when()`. This is necessary because:
- TCGA uses different names for the same biological site (e.g., "Upper Gum" and "Gum, NOS" are both gum)
- DESeq2 needs adequate samples per group (small groups <2 cannot be analyzed)
- The `TRUE ~ "CHECK_THIS"` safety net catches any unexpected values

#### 1.4 CPTAC-3 Download (`R scripts/05_CPTAC3_Download.r`)

Downloads CPTAC-3 RNA-seq data for validation:
- Queries clinical data first to identify OSCC-relevant cases
- Uses `tissue_or_organ_of_origin` to filter for oral cavity sites
- Handles duplicate barcodes (C3N → multiple CPT barcodes)
- Protein-coding gene filtering
- Saves per-site matrices to `Raw_count_matrix/RAW count matrix/CPTAC-3_Oral_Matrices/`

#### 1.5 GTEx Download (`R scripts/02_GTEx_Download.r`)

Downloads GTEx Salivary Gland data as healthy normal baseline:
- Uses **recount3** to access GTEx data
- Creates RSE (Ranged Summarized Experiment) object
- Computes read counts from recount3 counts
- Extracts clock gene expression for baseline comparison
- Plots clock gene expression boxplot
- Filters protein-coding genes
- Removes unexpressed genes
- Saves to `Raw_count_matrix/RAW count matrix/GTEx_Salivary_Gland/`

#### 1.6 GEO Dataset Download (`R scripts/06_GEO_GSE_Download.r`)

Downloads two GEO datasets for independent validation:

**GSE184616:**
- 27 paired tumor-normal samples
- Oral cavity sites: Tongue, Floor of Mouth, Gingivolingual sulcus, Palatal mucosa
- Counts are gene symbols (protein-coding filtered from TCGA gene list)
- Condition assigned via sample name suffix (-N = Normal, -P = Tumor)

**GSE186775:**
- 5 matched tumor-normal pairs
- Early-stage oral cavity OSCC
- Ensembl gene IDs (protein-coding filtered)
- Sample naming: C prefix = Tumor, N prefix = Normal

#### 1.7 Clinical & Biospecimen Processing (`scripts_for_creating a csv_ for Clinical and Biospecimen data from GDC portal/`)

Python scripts to extract structured clinical and biospecimen data from GDC TSV files:

| Script | Description |
|--------|-------------|
| `clinical.py` | Processes clinical TSV → Excel with sheets: Clinical Master, Exposure, Follow Up, Pathology Detail |
| `biospecimen.py` | Processes biospecimen TSV → Excel with sheets: Summary, Sample, Aliquot, Analyte, Portion, Slide |
| `clinical_cptac.py` | Same for CPTAC-3 clinical data |
| `biospecimen_cptac.py` | Same for CPTAC-3 biospecimen data |
| `tcga_plot.py` | Generates 12 publication-quality clinical/biospecimen plots |
| `TCGA_HNSC_Separate_Plots.py` | Additional TCGA-HNSC-specific plots |

---

### Phase 2: Data Processing & Quality Control

#### 2.1 Complete QC Pipeline (`R scripts/07_TCGA_QC_Pipeline.r`)

A comprehensive QC pipeline performed on the TCGA-HNSC count matrix. This is the most complex single script in the project, containing multiple analysis stages:

##### Step 1.1 — Library Size Check

Calculates total reads per sample and identifies low-quality samples:
- **Threshold**: 1 million reads minimum
- Generates three plots:
  1. Barplot of all samples ordered by library size (colored by Condition)
  2. Boxplot by Condition (Tumor vs Normal)
  3. Boxplot by Site
- All samples in TCGA-HNSC passed the 1M threshold ✅

##### Step 1.2 — Gene Filtering — Method Comparison

Compares three filtering approaches:
1. **Basic**: ≥10 counts in ≥10 samples
2. **CPM-based**: CPM > 1 in minimum group size samples
3. **filterByExpr**: DESeq2's recommended method

**Final approach** used a **Custom 6-Rule Filtering** strategy (see [Gene Filtering Strategy](#gene-filtering-strategy) below).

##### Step 1.3 — VST Normalization + PCA

- Variance Stabilizing Transformation (VST) for normalization
- PCA calculated on VST matrix
- 4-panel combined plot:
  1. PCA colored by Condition (Tumor vs Normal)
  2. PCA colored by Site
  3. PC1 vs PC3
  4. Scree plot
- Outlier detection (±3 SD on PC1)
- Two tumor outliers identified but **kept** in analysis

##### Step 1.4 — Sample Correlation Heatmap

- Pearson correlation on VST matrix
- Hierarchical clustering (ward.D2)
- Within-group and between-group correlation analysis
- Low correlation sample detection (< 0.85 threshold)
- Batch effect assessment using plate ID

##### Step 1.5 — Custom Gene Filtering (6-Rule)

The final filtering strategy applied to TCGA data:
- **Both Expressed**: ≥50% Normal AND ≥50% Tumor have count ≥10
- **Normal Specific (50%)**: ≥50% Normal, <50% Tumor
- **Tumor Specific (50%)**: <50% Normal, ≥50% Tumor
- **Normal Specific (Strict)**: ALL Normal ≥10, ALL Tumor <10
- **Tumor Specific (Strict)**: ALL Normal <10, ALL Tumor ≥10
- **Removed**: Both <50%

##### Step 2 — GAPDH Validation

As a quality assurance step, GAPDH expression was analyzed in the Tongue site:
- Bar chart of individual samples
- Density plot comparison
- Wilcoxon test for differential expression
- GAPDH confirmed as stably expressed (no significant difference between Tumor and Normal)

---

### Phase 3: Differential Expression Analysis (DESeq2)

#### 3.1 Tongue Site DESeq2 (`R scripts/08_DESeq2_Tongue_Template.r`)

Complete DESeq2 analysis for the Tongue (highest sample count):
1. **Load data**: Custom-filtered Tongue count matrix + metadata
2. **DESeqDataSet creation**: `design = ~Condition`
3. **Reference level**: Normal (baseline)
4. **Pre-filtering**: Row sums ≥ 10
5. **DESeq2**: Wald test for Tumor vs Normal
6. **LFC shrinkage**: ashr method (apeglm alternative)
7. **Gene symbol mapping**: Ensembl ID → Gene Symbol via `gene_id_symbol_map.csv`
8. **Results**: All genes, significant DEGs, upregulated, downregulated
9. **Circadian gene extraction**: CLOCK, BMAL1, PER1/2/3, CRY1/2, NR1D1/2, GAPDH, RORA/B/C + ACTB

#### 3.2 Remaining Sites DESeq2 (`R scripts/14_TCGA_DESeq2_PerSite_BalancedNormal.r`)

For sites without adequate normal samples, a **Pan-Oral Normal** strategy was used:

| Site | Normal Strategy | Tumor Samples | Normal Samples |
|------|----------------|---------------|----------------|
| **Tongue** | Own normal | ~100 | ~10 |
| **Floor_of_Mouth** | Own normal | 47 | 4 |
| **Other_and_ill_defined** | Own normal | 63 | 13 |
| **Cheek_Mucosa** | Pan-Oral Normal | varies | 29 (pooled) |
| **Gum** | Pan-Oral Normal | varies | 29 (pooled) |
| **Lip** | Pan-Oral Normal | varies | 29 (pooled) |
| **Palate** | Pan-Oral Normal | varies | 29 (pooled) |
| **Mouth_NOS** | Pan-Oral Normal | varies | 29 (pooled) |

Each analysis generates:
- Volcano plot (with circadian genes + ACTB highlighted)
- MA plot (with circadian genes highlighted)
- All_Genes_WithSymbols.csv
- Significant_DEGs.csv
- Circadian_ACTB_Results.csv
- Upregulated/Downregulated gene lists
- Normalized counts matrix

#### 3.3 CPTAC-3 DESeq2 & EdgeR (`R scripts/10_CPTAC3_QC_DESeq2_Tongue.r`)

Performs Quality Control and Differential Expression analysis on CPTAC-3 dataset. Focuses on CPTAC-3 Tongue specific profiling using EdgeR and DESeq2, validating results against the TCGA discovery cohort.

#### 3.4 TCGA-HNSC All-Sites Differential Expression (`R scripts/11_TCGA_DESeq2_AllSites_WithVolcano.r`)

Runs complete DESeq2 differential expression analysis on custom-filtered TCGA-HNSC data pooled across all oral cavity sites. Generates volcano plots highlighting key circadian regulatory genes.

#### 3.5 GEO Dataset Analysis (`R scripts/13_GEO_QC_DatasetInspection.r`)

A unified QC + DESeq2 pipeline function (`run_qc_deseq2_pipeline()`) processes both GSE184616 and GSE186775:
- Library size check
- Custom 6-rule gene filtering
- VST normalization + PCA
- Correlation heatmap
- Outlier detection
- DESeq2 analysis
- Volcano/MA plots with circadian gene highlighting
- All results saved to organized folders

---

### Phase 4: Visualization & Interpretation

#### 4.1 Publication-Ready Volcano Plots (`R scripts/12_Volcano_CircadianGenes_ACTB_Labeling.r`)

A reusable function `make_volcano_from_csv()` generates consistent volcano plots for all datasets:

**Highlighting strategy:**
- 🔴 **Upregulated**: Red points
- 🔵 **Downregulated**: Blue points
- ⚪ **Not significant**: Gray points
- 🟡 **Circadian genes**: Yellow-filled circles with black border
- 🟢 **ACTB** (housekeeping control): Green diamond shape

**Four plots generated:**
1. TCGA All Sites
2. TCGA Tongue
3. CPTAC-3 All Sites
4. CPTAC-3 Tongue

#### 4.2 Clinical/Biospecimen Visualizations

Python scripts in `scripts_for_creating a csv_ for Clinical and Biospecimen data from GDC portal/` generate 12+ figures:
- Cases per primary site
- Sample type distribution
- Tumor vs Normal donut chart
- Gender/race/vital status distributions
- Age at diagnosis histogram
- AJCC stage distribution
- Treatment types
- Sample preservation methods

---

## Gene Filtering Strategy

The project employs a **custom 6-rule filtering approach** that preserves biologically meaningful expression patterns:

```
                    Normal samples (≥50% with count ≥10)
                    ┌──────────────────┬──────────────────┐
                    │       YES        │        NO        │
┌──────────────────┼──────────────────┼──────────────────┤
│ Tumor samples    │   Both           │   Tumor          │
│ (≥50% with       │   Expressed      │   Specific       │
│ count ≥10)       │   (KEEP)         │   (KEEP)         │
├──────────────────┼──────────────────┼──────────────────┤
│ Tumor samples    │   Normal         │   REMOVED        │
│ (<50% with       │   Specific       │   (lowly         │
│ count ≥10)       │   (KEEP)         │   expressed)     │
└──────────────────┴──────────────────┴──────────────────┘
```

**Strict versions** (100% rules) added for:
- **Tumor_Specific_Strict**: ALL Normal < 10 count AND ALL Tumor ≥ 10
- **Normal_Specific_Strict**: ALL Tumor < 10 count AND ALL Normal ≥ 10

**TCGA Results:**
| Category | Genes Kept |
|----------|-----------|
| Both Expressed | ~14,500 |
| Normal Specific (50%) | ~200 |
| Normal Specific (Strict) | ~5 |
| Tumor Specific (50%) | ~600 |
| Tumor Specific (Strict) | ~15 |
| **Total Kept** | **~15,391** |
| **Removed** | **~4,087** |

---

## Circadian Clock Genes Analyzed

| Gene | Full Name | Function | Ensembl ID |
|------|-----------|----------|------------|
| **CLOCK** | Circadian Locomotor Output Cycles Kaput | Core circadian regulator | ENSG00000134852 |
| **BMAL1** (ARNTL) | Brain and Muscle ARNT-Like 1 | CLOCK heterodimer partner | ENSG00000133794 |
| **PER1** | Period Circadian Regulator 1 | Repressor complex | ENSG00000179094 |
| **PER2** | Period Circadian Regulator 2 | Repressor complex | ENSG00000132326 |
| **PER3** | Period Circadian Regulator 3 | Repressor complex | ENSG00000173153 |
| **CRY1** | Cryptochrome Circadian Regulator 1 | Repressor complex | ENSG00000008405 |
| **CRY2** | Cryptochrome Circadian Regulator 2 | Repressor complex | ENSG00000121671 |
| **NR1D1** (REV-ERBα) | Nuclear Receptor Subfamily 1 Group D Member 1 | Transcriptional repressor | ENSG00000126368 |
| **NR1D2** (REV-ERBβ) | Nuclear Receptor Subfamily 1 Group D Member 2 | Transcriptional repressor | ENSG00000156593 |
| **RORA** | RAR-Related Orphan Receptor A | Positive regulator | ENSG00000156687 |
| **RORB** | RAR-Related Orphan Receptor B | Positive regulator | ENSG00000198963 |
| **RORC** | RAR-Related Orphan Receptor C | Positive regulator | ENSG00000143365 |

**Housekeeping control:** **ACTB** (Beta-actin, ENSG00000075624)

**Additional control:** **GAPDH** (Glyceraldehyde-3-Phosphate Dehydrogenase, ENSG00000111640)
- Validated as stably expressed in Tongue site (no significant tumor vs normal difference)

---

## Oral Cavity Sites Analyzed

| Site Group | TCGA Samples (Tumor/Normal) | CPTAC-3 | GSE184616 | GSE186775 |
|------------|---------------------------|---------|-----------|-----------|
| **Tongue** | Primary focus | ✓ | ✓ | — |
| **Floor of Mouth** | 47T / 4N | — | ✓ | — |
| **Gum** | 58T / 0N | ✓ | ✓ (gingivolingual) | — |
| **Cheek Mucosa** | 8T / 0N | ✓ | — | — |
| **Lip** | 5T / 0N | ✓ | — | — |
| **Palate** | 15T / 0N | — | ✓ (palatal mucosa) | — |
| **Mouth NOS** | 24T / 1N | — | — | — |
| **Other & Ill-defined** | 63T / 13N | ✓ | — | — |
| **Oral Cavity (pooled)** | — | — | — | 5T / 5N |

**GTEx Salivary Gland**: 178 normal samples (healthy baseline)

---

## Results Summary

### Key Output Files

| File | Description |
|------|-------------|
| `DESeq2 results/Volcano_TCGA_Tongue_Labeled.png` | TCGA Tongue volcano plot (circadian + ACTB highlighted) |
| `DESeq2 results/Volcano_TCGA_AllSites_Labeled.png` | TCGA All Sites volcano plot |
| `DESeq2 results/Volcano_CPTAC3_Tongue_Labeled.png` | CPTAC-3 Tongue volcano plot |
| `DESeq2 results/Volcano_CPTAC3_AllSites_Labeled.png` | CPTAC-3 All Sites volcano plot |
| `QC_plot/QC_PCA_Custom_Filtered_TCGA.png` | PCA after custom filtering |
| `QC_plot/QC_Correlation_Heatmap_Custom_TCGA_v2.png` | Sample correlation heatmap |
| `GEO-Results/GSE184616_DESeq2_Results/GSE184616_Circadian_ACTB_Results.csv` | Circadian gene DESeq2 results for GSE184616 |
| `GEO-Results/GSE186775_DESeq2_Results/GSE186775_Circadian_ACTB_Results.csv` | Circadian gene DESeq2 results for GSE186775 |
| `see this/DESeq2_AllSites_SummaryTable.csv` | Combined summary across all TCGA sites |
| `gene_id_symbol_map.csv` | Ensembl ID → Gene Symbol mapping (14,064 genes) |

### Circadian Gene Dysregulation Patterns

The project reveals consistent dysregulation patterns across multiple independent datasets:
- Several core clock genes show altered expression in OSCC tumors compared to normal tissue
- Findings are validated across TCGA-HNSC, CPTAC-3, and GEO cohorts
- Site-specific differences exist (tongue vs other oral cavity subsites)
- ACTB serves as a stable housekeeping control across conditions

---

## Reproducing the Analysis

### Prerequisites

**R (≥ 4.2)** with packages:
```r
# Bioconductor
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "TCGAbiolinks",         # GDC data access
  "recount3",             # TCGA/GTEx access
  "DESeq2",               # Differential expression analysis
  "edgeR",                # CPTAC-3 EdgeR analysis
  "SummarizedExperiment", # RSE object manipulation
  "ashr",                 # LFC shrinkage
  "biomaRt",              # Gene annotation
  "GEOquery"              # GEO dataset query
), update = FALSE)

# CRAN
install.packages(c(
  "ggplot2", "ggrepel", "dplyr", "tidyr", "tidyverse",
  "pheatmap", "RColorBrewer", "gridExtra", "scales"
))
```

**Python (≥ 3.8)** with packages:
```bash
pip install pandas matplotlib seaborn openpyxl
```

### Execution Order

Follow these steps to run the pipeline:

```
Step 1: Setup & Data Exploration
├── R scripts/01_TCGA_Query_Projects.r             # Explore TCGA/GTEx datasets
└── scripts_for_creating.../clinical.py & biospecimen.py  # Create GDC clinical sheets first

Step 2: Data Download
├── R scripts/02_GTEx_Download.r                   # Download healthy salivary gland data
├── R scripts/03_TCGA_HNSC_Download_v1.r           # Download TCGA-HNSC STAR counts (V1)
├── R scripts/04_TCGA_HNSC_Download_v2_PerSite.r   # Download TCGA site-specific STAR counts (V2)
├── R scripts/05_CPTAC3_Download.r                 # Download CPTAC-3 counts
└── R scripts/06_GEO_GSE_Download.r                # Download GEO cohorts (GSE184616 & GSE186775)

Step 3: Quality Control & Demographics
├── R scripts/07_TCGA_QC_Pipeline.r                # Perform thorough TCGA-HNSC QC
├── scripts_for_creating.../tcga_plot.py           # Clinical demographic plots
└── scripts_for_creating.../TCGA_HNSC_Separate_Plots.py # Additional TCGA plots

Step 4: Differential Expression Analysis
├── R scripts/08_DESeq2_Tongue_Template.r          # Tongue TCGA analysis template
├── R scripts/10_CPTAC3_QC_DESeq2_Tongue.r         # CPTAC-3 Tongue QC & DESeq2/EdgeR analysis
├── R scripts/11_TCGA_DESeq2_AllSites_WithVolcano.r # TCGA all-sites DESeq2 and Volcano
├── R scripts/13_GEO_QC_DatasetInspection.r        # QC + DESeq2 pipeline for validation cohorts
└── R scripts/14_TCGA_DESeq2_PerSite_BalancedNormal.r # TCGA site-specific analysis (pooled normals)

Step 5: Final Publication Visualization
└── R scripts/12_Volcano_CircadianGenes_ACTB_Labeling.r # Generate publication-quality volcano plots
```

---

## Requirements

### R Packages
| Package | Version | Purpose |
|---------|---------|---------|
| TCGAbiolinks | ≥ 2.30 | GDC data query/download |
| recount3 | ≥ 1.10 | TCGA/GTEx recount3 access |
| DESeq2 | ≥ 1.42 | Differential expression |
| edgeR | ≥ 4.0 | CPTAC-3 differential analysis |
| SummarizedExperiment | ≥ 1.32 | Ranged Summarized Experiment |
| ashr | ≥ 2.2 | LFC shrinkage |
| GEOquery | ≥ 2.70 | GEO data access |
| biomaRt | ≥ 2.58 | Gene annotation |
| ggplot2 | ≥ 3.5 | Visualization |
| ggrepel | ≥ 0.9 | Non-overlapping labels |
| pheatmap | ≥ 1.0 | Heatmaps |
| RColorBrewer | ≥ 1.1 | Color palettes |
| gridExtra | ≥ 2.3 | Multi-panel layouts |

### Python Packages
| Package | Purpose |
|---------|---------|
| pandas | Data manipulation |
| matplotlib | Clinical/biospecimen plots |
| seaborn | Statistical visualizations |
| openpyxl | Excel file processing |

### System Requirements
- **RAM**: ≥ 16 GB recommended (TCGA data is large)
- **Storage**: ≥ 50 GB free space (after downloads)
- **Internet**: Stable connection for GDC/GEO/GTEx downloads
- **OS**: Windows/Linux/MacOS (file paths in scripts use Windows paths — adjust `setwd()` for your OS)

---

## Project Size

| **Total Storage** | ~514 MB |
| **Key Data Products** | 8 per-site count matrices, 8+ DESeq2 result sets, 12+ QC plots, 12 clinical plots, 4 publication volcano plots |

### Storage Breakdown

| Category | Size |
|----------|------|
| Raw count matrices (CSV) | Largest portion — gene × sample matrices for TCGA, CPTAC-3, GTEx, GEO |
| DESeq2 result files | All_Genes + Significant + Circadian + Normalized Counts per site |
| QC plots | Library size, PCA, gene filtering, correlation heatmaps |
| Clinical/biospecimen Excel files | TCGA-HNSC + CPTAC-3 clinical data |
| Scripts (R + Python) | ~35 source files |
| Research papers & reports | Supporting literature PDFs and reports |

> **Note:** Raw RNA-seq data downloaded from GDC (~15-20 GB) is cached separately and not included in this project size. The ~514 MB represents only the processed output files, scripts, and results.

---

## License

This project is developed for the **SRIP (Summer Research Internship Program)** internship. All data used is from public repositories (TCGA, CPTAC-3, GTEx, GEO) and should be cited according to their respective data usage policies.

---

## Author

**Sanjay Parihar**  
*Investigating Circadian Clock Dysregulation in Oral Squamous Cell Carcinoma (OSCC)*
