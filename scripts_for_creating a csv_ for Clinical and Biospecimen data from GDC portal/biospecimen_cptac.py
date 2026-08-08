import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
import warnings
warnings.filterwarnings('ignore')

# ── Load all Biospecimen TSV files ──────────────────────────────────────────
base = 'TCGA-CPTAC3/biospecimen.cohort.2026-05-21'

sample  = pd.read_csv(base + '/sample.tsv',  sep='\t', dtype=str, na_values=["'--", "--"])
aliquot = pd.read_csv(base + '/aliquot.tsv', sep='\t', dtype=str, na_values=["'--", "--"])
analyte = pd.read_csv(base + '/analyte.tsv', sep='\t', dtype=str, na_values=["'--", "--"])
portion = pd.read_csv(base + '/portion.tsv', sep='\t', dtype=str, na_values=["'--", "--"])
slide   = pd.read_csv(base + '/slide.tsv',   sep='\t', dtype=str, na_values=["'--", "--"])

# ── SHEET 1: Sample Master ──────────────────────────────────────────────────
sample_cols = {
    'cases.submitter_id':                       'Case ID',
    'project.project_id':                       'Project',
    'cases.case_id':                            'Case UUID',
    'samples.submitter_id':                     'Sample ID',
    'samples.sample_id':                        'Sample UUID',
    'samples.sample_type':                      'Sample Type',
    'samples.tissue_type':                      'Tissue Type',
    'samples.tumor_descriptor':                 'Tumor Descriptor',
    'samples.biospecimen_anatomic_site':        'Anatomic Site',
    'samples.biospecimen_laterality':           'Laterality',
    'samples.preservation_method':              'Preservation Method',
    'samples.method_of_sample_procurement':     'Procurement Method',
    'samples.diagnosis_pathologically_confirmed': 'Pathology Confirmed',
    'samples.initial_weight':                   'Initial Weight',
    'samples.current_weight':                   'Current Weight',
    'samples.longest_dimension':                'Longest Dimension',
    'samples.intermediate_dimension':           'Intermediate Dimension',
    'samples.shortest_dimension':               'Shortest Dimension',
    'samples.days_to_collection':               'Days to Collection',
    'samples.days_to_sample_procurement':       'Days to Procurement',
    'samples.freezing_method':                  'Freezing Method',
    'samples.time_between_excision_and_freezing': 'Time Excision to Freeze',
    'samples.time_between_clamping_and_freezing': 'Time Clamp to Freeze',
    'samples.specimen_type':                    'Specimen Type',
    'samples.tissue_collection_type':           'Collection Type',
    'samples.state':                            'State',
}
avail_s = {k: v for k, v in sample_cols.items() if k in sample.columns}
sample_df = sample[list(avail_s.keys())].copy()
sample_df.rename(columns=avail_s, inplace=True)
sample_df.reset_index(drop=True, inplace=True)

# ── SHEET 2: Aliquot ────────────────────────────────────────────────────────
aliquot_cols = {
    'cases.submitter_id':                       'Case ID',
    'samples.submitter_id':                     'Sample ID',
    'aliquots.submitter_id':                    'Aliquot ID',
    'aliquots.aliquot_id':                      'Aliquot UUID',
    'aliquots.analyte_type':                    'Analyte Type',
    'aliquots.concentration':                   'Concentration',
    'aliquots.aliquot_quantity':                'Quantity',
    'aliquots.aliquot_volume':                  'Volume',
    'aliquots.amount':                          'Amount',
    'aliquots.source_center':                   'Source Center',
    'aliquots.no_matched_normal_wgs':           'No Matched Normal WGS',
    'aliquots.no_matched_normal_wxs':           'No Matched Normal WXS',
    'aliquots.selected_normal_wgs':             'Selected Normal WGS',
    'aliquots.selected_normal_wxs':             'Selected Normal WXS',
    'aliquots.state':                           'State',
}
avail_a = {k: v for k, v in aliquot_cols.items() if k in aliquot.columns}
aliquot_df = aliquot[list(avail_a.keys())].copy()
aliquot_df.rename(columns=avail_a, inplace=True)
aliquot_df.reset_index(drop=True, inplace=True)

# ── SHEET 3: Analyte ────────────────────────────────────────────────────────
analyte_cols = {
    'cases.submitter_id':                       'Case ID',
    'samples.submitter_id':                     'Sample ID',
    'analytes.submitter_id':                    'Analyte ID',
    'analytes.analyte_id':                      'Analyte UUID',
    'analytes.analyte_type':                    'Analyte Type',
    'analytes.concentration':                   'Concentration',
    'analytes.amount':                          'Amount',
    'analytes.analyte_quantity':                'Quantity',
    'analytes.analyte_volume':                  'Volume',
    'analytes.a260_a280_ratio':                 'A260/A280 Ratio',
    'analytes.rna_integrity_number':            'RNA Integrity Number (RIN)',
    'analytes.ribosomal_rna_28s_16s_ratio':     '28S/16S rRNA Ratio',
    'analytes.ribosomal_rna_28s_18s_ratio':     '28S/18S rRNA Ratio',
    'analytes.dna_integrity_number':            'DNA Integrity Number',
    'analytes.experimental_protocol_type':      'Protocol Type',
    'analytes.spectrophotometer_method':        'Spectrophotometer Method',
    'analytes.normal_tumor_genotype_snp_match': 'Normal-Tumor SNP Match',
    'analytes.state':                           'State',
}
avail_an = {k: v for k, v in analyte_cols.items() if k in analyte.columns}
analyte_df = analyte[list(avail_an.keys())].copy()
analyte_df.rename(columns=avail_an, inplace=True)
analyte_df.reset_index(drop=True, inplace=True)

# ── SHEET 4: Portion ────────────────────────────────────────────────────────
portion_cols = {
    'cases.submitter_id':                       'Case ID',
    'samples.submitter_id':                     'Sample ID',
    'portions.submitter_id':                    'Portion ID',
    'portions.portion_id':                      'Portion UUID',
    'portions.portion_number':                  'Portion Number',
    'portions.weight':                          'Weight',
    'portions.is_ffpe':                         'Is FFPE',
    'portions.creation_datetime':               'Creation Date',
    'portions.state':                           'State',
}
avail_p = {k: v for k, v in portion_cols.items() if k in portion.columns}
portion_df = portion[list(avail_p.keys())].copy()
portion_df.rename(columns=avail_p, inplace=True)

# Fix Unix timestamp → readable date
def convert_unix_date(val):
    try:
        return pd.to_datetime(float(val), unit='s').strftime('%d-%b-%Y')
    except:
        return ''

if 'Creation Date' in portion_df.columns:
    portion_df['Creation Date'] = portion_df['Creation Date'].apply(
        lambda x: convert_unix_date(x) if pd.notna(x) and str(x).strip() not in ['', 'nan', 'None'] else ''
    )

portion_df.reset_index(drop=True, inplace=True)

# ── SHEET 5: Slide ──────────────────────────────────────────────────────────
slide_cols = {
    'cases.submitter_id':                       'Case ID',
    'samples.submitter_id':                     'Sample ID',
    'portions.submitter_id':                    'Portion ID',
    'slides.submitter_id':                      'Slide ID',
    'slides.slide_id':                          'Slide UUID',
    'slides.section_location':                  'Section Location',
    'slides.percent_tumor_cells':               '% Tumor Cells',
    'slides.percent_tumor_nuclei':              '% Tumor Nuclei',
    'slides.percent_normal_cells':              '% Normal Cells',
    'slides.percent_stromal_cells':             '% Stromal Cells',
    'slides.percent_necrosis':                  '% Necrosis',
    'slides.percent_lymphocyte_infiltration':   '% Lymphocyte Infiltration',
    'slides.percent_inflam_infiltration':       '% Inflammatory Infiltration',
    'slides.percent_monocyte_infiltration':     '% Monocyte Infiltration',
    'slides.percent_neutrophil_infiltration':   '% Neutrophil Infiltration',
    'slides.percent_eosinophil_infiltration':   '% Eosinophil Infiltration',
    'slides.percent_granulocyte_infiltration':  '% Granulocyte Infiltration',
    'slides.percent_sarcomatoid_features':      '% Sarcomatoid Features',
    'slides.tissue_microarray_coordinates':     'TMA Coordinates',
    'slides.state':                             'State',
}
avail_sl = {k: v for k, v in slide_cols.items() if k in slide.columns}
slide_df = slide[list(avail_sl.keys())].copy()
slide_df.rename(columns=avail_sl, inplace=True)
slide_df.reset_index(drop=True, inplace=True)

# ── SHEET 6: Summary (merged Sample + Aliquot key info) ─────────────────────
summary_df = sample_df[['Case ID', 'Sample ID', 'Project', 'Sample Type',
                          'Tissue Type', 'Tumor Descriptor', 'Anatomic Site',
                          'Preservation Method', 'Procurement Method',
                          'Days to Collection']].drop_duplicates(subset=['Case ID','Sample ID'])

aliquot_summary = aliquot_df.groupby('Case ID').agg(
    Total_Aliquots=('Aliquot ID', 'count'),
    Analyte_Types=('Analyte Type', lambda x: ', '.join(sorted(set(x.dropna())))),
).reset_index()

summary_df = summary_df.merge(aliquot_summary, on='Case ID', how='left')
summary_df.rename(columns={'Total_Aliquots': 'Total Aliquots', 'Analyte_Types': 'Analyte Types'}, inplace=True)

# ── Write to Excel ──────────────────────────────────────────────────────────
output = 'CPTAC3_Biospecimen_Data.xlsx'

with pd.ExcelWriter(output, engine='openpyxl') as writer:
    summary_df.to_excel(writer,  sheet_name='Summary',  index=False)
    sample_df.to_excel(writer,   sheet_name='Sample',   index=False)
    aliquot_df.to_excel(writer,  sheet_name='Aliquot',  index=False)
    analyte_df.to_excel(writer,  sheet_name='Analyte',  index=False)
    portion_df.to_excel(writer,  sheet_name='Portion',  index=False)
    slide_df.to_excel(writer,    sheet_name='Slide',    index=False)

# ── Formatting ──────────────────────────────────────────────────────────────
wb = load_workbook(output)

sheet_colors = {
    'Summary':  '0B3D91',   # deep blue
    'Sample':   '145A32',   # dark green
    'Aliquot':  '7B241C',   # dark red
    'Analyte':  '6C3483',   # purple
    'Portion':  '117A65',   # teal
    'Slide':    '784212',   # brown
}

ALT_FILL   = PatternFill('solid', start_color='EAF2FF')
WHITE_FILL = PatternFill('solid', start_color='FFFFFF')
HEADER_FILL = PatternFill('solid', start_color='1F3864')
CELL_FONT  = Font(name='Arial', size=9)
HEADER_FONT = Font(name='Arial', bold=True, color='FFFFFF', size=10)
CENTER     = Alignment(horizontal='center', vertical='center')
LEFT       = Alignment(horizontal='left',   vertical='center')
thin       = Side(style='thin', color='CCCCCC')
BORDER     = Border(left=thin, right=thin, top=thin, bottom=thin)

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
print(f"  Summary records: {len(summary_df)}")
print(f"  Sample records: {len(sample_df)}")
print(f"  Aliquot records: {len(aliquot_df)}")
print(f"  Analyte records: {len(analyte_df)}")
print(f"  Portion records: {len(portion_df)}")
print(f"  Slide records: {len(slide_df)}")
