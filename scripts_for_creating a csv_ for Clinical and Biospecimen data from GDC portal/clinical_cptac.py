import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
import warnings
warnings.filterwarnings('ignore')

# ── Load all Clinical TSV files ─────────────────────────────────────────────
base = 'TCGA-CPTAC3/clinical.cohort.2026-05-21'

clinical     = pd.read_csv(base + '/clinical.tsv',         sep='\t', dtype=str, na_values=["'--", "--"])
exposure     = pd.read_csv(base + '/exposure.tsv',         sep='\t', dtype=str, na_values=["'--", "--"])
follow_up    = pd.read_csv(base + '/follow_up.tsv',        sep='\t', dtype=str, na_values=["'--", "--"])
pathology    = pd.read_csv(base + '/pathology_detail.tsv', sep='\t', dtype=str, na_values=["'--", "--"])
family       = pd.read_csv(base + '/family_history.tsv',   sep='\t', dtype=str, na_values=["'--", "--"])

# ── Key columns for MASTER SHEET (most important for research) ──────────────
master_cols = {
    # Identity
    'cases.submitter_id':                        'Case ID',
    'cases.case_id':                             'Case UUID',
    'project.project_id':                        'Project',
    # Patient demographics
    'demographic.gender':                        'Gender',
    'demographic.age_at_index':                  'Age at Index',
    'demographic.vital_status':                  'Vital Status',
    'demographic.race':                          'Race',
    'demographic.ethnicity':                     'Ethnicity',
    'demographic.country_of_residence_at_enrollment': 'Country',
    'demographic.year_of_birth':                 'Year of Birth',
    'demographic.year_of_death':                 'Year of Death',
    'demographic.days_to_death':                 'Days to Death',
    # Disease
    'cases.disease_type':                        'Disease Type',
    'cases.primary_site':                        'Primary Site',
    'diagnoses.primary_diagnosis':               'Primary Diagnosis',
    'diagnoses.tissue_or_organ_of_origin':       'Tissue/Organ of Origin',
    'diagnoses.site_of_resection_or_biopsy':     'Site of Resection/Biopsy',
    'diagnoses.age_at_diagnosis':                'Age at Diagnosis',
    'diagnoses.year_of_diagnosis':               'Year of Diagnosis',
    'diagnoses.morphology':                      'Morphology',
    'diagnoses.icd_10_code':                     'ICD-10 Code',
    # Staging
    'diagnoses.ajcc_pathologic_stage':           'AJCC Pathologic Stage',
    'diagnoses.ajcc_pathologic_t':               'AJCC T',
    'diagnoses.ajcc_pathologic_n':               'AJCC N',
    'diagnoses.ajcc_pathologic_m':               'AJCC M',
    'diagnoses.ajcc_clinical_stage':             'AJCC Clinical Stage',
    'diagnoses.tumor_grade':                     'Tumor Grade',
    # Diagnosis details
    'diagnoses.prior_malignancy':                'Prior Malignancy',
    'diagnoses.prior_treatment':                 'Prior Treatment',
    'diagnoses.progression_or_recurrence':       'Progression/Recurrence',
    'diagnoses.last_known_disease_status':       'Last Known Disease Status',
    'diagnoses.days_to_last_follow_up':          'Days to Last Follow Up',
    'diagnoses.days_to_diagnosis':               'Days to Diagnosis',
    # Treatment
    'treatments.treatment_type':                 'Treatment Type',
    'treatments.treatment_or_therapy':           'Treatment or Therapy',
    'treatments.treatment_outcome':              'Treatment Outcome',
    'treatments.therapeutic_agents':             'Therapeutic Agents',
    'treatments.treatment_intent_type':          'Treatment Intent',
    'treatments.days_to_treatment_start':        'Days to Treatment Start',
    'treatments.days_to_treatment_end':          'Days to Treatment End',
}

# Select only columns that exist
available_master = {k: v for k, v in master_cols.items() if k in clinical.columns}
master_df = clinical[list(available_master.keys())].copy()
master_df.rename(columns=available_master, inplace=True)

# Convert Age at Diagnosis from Unix timestamp (days) to numeric years
if 'Age at Diagnosis' in master_df.columns:
    def convert_age_to_years(val):
        try:
            if pd.notna(val) and str(val).strip() not in ['', 'nan', 'None', "'--", '--']:
                # Convert days to years (divide by 365.25)
                age_days = float(val)
                age_years = int(age_days / 365.25)
                return str(age_years)
            return ''
        except:
            return ''
    
    master_df['Age at Diagnosis'] = master_df['Age at Diagnosis'].apply(convert_age_to_years)

master_df.drop_duplicates(subset=['Case ID'], keep='first', inplace=True)
master_df.reset_index(drop=True, inplace=True)

# ── Exposure sheet ──────────────────────────────────────────────────────────
exp_keep = ['cases.submitter_id','exposures.alcohol_history','exposures.alcohol_intensity',
            'exposures.cigarettes_per_day','exposures.pack_years_smoked',
            'exposures.tobacco_smoking_status','exposures.type_of_tobacco_used',
            'exposures.tobacco_smoking_onset_year','exposures.tobacco_smoking_quit_year',
            'exposures.exposure_type']
exp_cols = {c: c.replace('exposures.','').replace('_',' ').title() for c in exp_keep}
exp_cols['cases.submitter_id'] = 'Case ID'
available_exp = {k: v for k, v in exp_cols.items() if k in exposure.columns}
exp_df = exposure[list(available_exp.keys())].copy()
exp_df.rename(columns=available_exp, inplace=True)
exp_df.drop_duplicates(subset=['Case ID'], keep='first', inplace=True)

# ── Follow-up sheet ─────────────────────────────────────────────────────────
fu_keep = ['cases.submitter_id','follow_ups.days_to_follow_up','follow_ups.disease_response',
           'follow_ups.progression_or_recurrence','follow_ups.progression_or_recurrence_type',
           'follow_ups.first_event','follow_ups.days_to_recurrence',
           'follow_ups.timepoint_category','follow_ups.ecog_performance_status']
fu_cols = {c: c.replace('follow_ups.','').replace('_',' ').title() for c in fu_keep}
fu_cols['cases.submitter_id'] = 'Case ID'
available_fu = {k: v for k, v in fu_cols.items() if k in follow_up.columns}
fu_df = follow_up[list(available_fu.keys())].copy()
fu_df.rename(columns=available_fu, inplace=True)

# ── Pathology sheet ─────────────────────────────────────────────────────────
path_keep = ['cases.submitter_id','pathology_details.lymph_node_involvement',
             'pathology_details.lymph_nodes_positive','pathology_details.lymph_nodes_tested',
             'pathology_details.margin_status','pathology_details.perineural_invasion_present',
             'pathology_details.vascular_invasion_present','pathology_details.extracapsular_extension',
             'pathology_details.tumor_thickness','pathology_details.greatest_tumor_dimension',
             'pathology_details.necrosis_present','pathology_details.lymphatic_invasion_present',
             'pathology_details.residual_tumor']
path_cols = {c: c.replace('pathology_details.','').replace('_',' ').title() for c in path_keep}
path_cols['cases.submitter_id'] = 'Case ID'
available_path = {k: v for k, v in path_cols.items() if k in pathology.columns}
path_df = pathology[list(available_path.keys())].copy()
path_df.rename(columns=available_path, inplace=True)
path_df.drop_duplicates(subset=['Case ID'], keep='first', inplace=True)

# ── Family History sheet ────────────────────────────────────────────────────
fam_keep = ['cases.submitter_id','family_histories.relationship_type','family_histories.relative_with_cancer_history',
            'family_histories.cancer_type','family_histories.relative_age_at_cancer_diagnosis']
fam_cols = {c: c.replace('family_histories.','').replace('_',' ').title() for c in fam_keep}
fam_cols['cases.submitter_id'] = 'Case ID'
available_fam = {k: v for k, v in fam_cols.items() if k in family.columns}
fam_df = family[list(available_fam.keys())].copy()
fam_df.rename(columns=available_fam, inplace=True)

# ── Write to Excel ──────────────────────────────────────────────────────────
output = 'CPTAC3_Clinical_Data.xlsx'

with pd.ExcelWriter(output, engine='openpyxl') as writer:
    master_df.to_excel(writer,   sheet_name='Clinical Master',  index=False)
    exp_df.to_excel(writer,      sheet_name='Exposure',         index=False)
    fu_df.to_excel(writer,       sheet_name='Follow Up',        index=False)
    path_df.to_excel(writer,     sheet_name='Pathology Detail', index=False)
    fam_df.to_excel(writer,      sheet_name='Family History',   index=False)

# ── Formatting ──────────────────────────────────────────────────────────────
wb = load_workbook(output)

HEADER_FILL   = PatternFill('solid', start_color='1F3864')   # dark navy
ALT_FILL      = PatternFill('solid', start_color='EEF2F7')   # light blue-grey
WHITE_FILL    = PatternFill('solid', start_color='FFFFFF')
HEADER_FONT   = Font(name='Arial', bold=True, color='FFFFFF', size=10)
CELL_FONT     = Font(name='Arial', size=9)
CENTER        = Alignment(horizontal='center', vertical='center', wrap_text=False)
LEFT          = Alignment(horizontal='left',   vertical='center', wrap_text=False)
thin          = Side(style='thin', color='D0D0D0')
BORDER        = Border(left=thin, right=thin, top=thin, bottom=thin)

sheet_colors = {
    'Clinical Master':  '1F3864',
    'Exposure':         '1A5276',
    'Follow Up':        '117A65',
    'Pathology Detail': '6E2F8B',
    'Family History':   'A93226',
}

for shname, hex_color in sheet_colors.items():
    if shname not in wb.sheetnames:
        continue
    ws = wb[shname]
    ws.sheet_properties.tabColor = hex_color

    # Header row
    for cell in ws[1]:
        cell.font      = HEADER_FONT
        cell.fill      = PatternFill('solid', start_color=hex_color)
        cell.alignment = CENTER
        cell.border    = BORDER

    # Data rows with alternating fill
    for row_idx, row in enumerate(ws.iter_rows(min_row=2), start=2):
        fill = ALT_FILL if row_idx % 2 == 0 else WHITE_FILL
        for cell in row:
            cell.font      = CELL_FONT
            cell.fill      = fill
            cell.alignment = LEFT
            cell.border    = BORDER
            # Clean up None display
            if cell.value is None or str(cell.value).strip() in ['nan', 'None', "'--", '--']:
                cell.value = ''

    # Auto-fit columns (cap at 45)
    for col in ws.columns:
        max_len = max((len(str(c.value)) if c.value else 0) for c in col)
        ws.column_dimensions[get_column_letter(col[0].column)].width = min(max_len + 3, 45)

    # Freeze top row
    ws.freeze_panes = 'A2'

    # Auto-filter
    ws.auto_filter.ref = ws.dimensions

wb.save(output)
print(f"✓ Done! Excel file created: {output}")
print(f"  Clinical Master records: {len(master_df)}")
print(f"  Exposure records: {len(exp_df)}")
print(f"  Follow-up records: {len(fu_df)}")
print(f"  Pathology records: {len(path_df)}")
print(f"  Family History records: {len(fam_df)}")
