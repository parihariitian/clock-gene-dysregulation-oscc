"""
TCGA-HNSC Visualization Script
================================
Generates 12 publication-quality plots from Clinical and Biospecimen Excel files.

Requirements:
    pip install pandas matplotlib seaborn openpyxl

Usage:
    python tcga_visualizations.py

Output:
    All plots saved in a folder called  TCGA_Plots/  in the same directory.
"""

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import os
import warnings
warnings.filterwarnings('ignore')

# ── CONFIG ─────────────────────────────────────────────────────────────────
CLINICAL_FILE     = 'TCGA-HNSC 250 cases/TCGA_HNSC_Clinical_Data_New.xlsx'
BIOSPECIMEN_FILE  = 'TCGA-HNSC 250 cases/TCGA_HNSC_Biospecimen_Data_New.xlsx'
OUTPUT_FOLDER     = 'TCGA_Plots'

# Colour palette
C_TUMOR   = '#C0392B'   # red   — tumor
C_NORMAL  = '#1A5276'   # navy  — normal
C_MALE    = '#2980B9'   # blue  — male
C_FEMALE  = '#E74C3C'   # rose  — female
C_ALIVE   = '#27AE60'   # green — alive
C_DEAD    = '#7F8C8D'   # grey  — dead
PALETTE   = ['#1F3864','#2E75B6','#C0392B','#27AE60','#F39C12',
             '#8E44AD','#16A085','#E67E22','#2C3E50','#D35400']

os.makedirs(OUTPUT_FOLDER, exist_ok=True)

def save(fig, name):
    path = os.path.join(OUTPUT_FOLDER, name)
    fig.savefig(path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  Saved → {path}")

# ── LOAD DATA ──────────────────────────────────────────────────────────────
print("\nLoading data...")
clin  = pd.read_excel(CLINICAL_FILE,    sheet_name='Clinical Master')
exp   = pd.read_excel(CLINICAL_FILE,    sheet_name='Exposure')
bio   = pd.read_excel(BIOSPECIMEN_FILE, sheet_name='Sample')
slide = pd.read_excel(BIOSPECIMEN_FILE, sheet_name='Slide')
print(f"  Clinical : {len(clin)} patients")
print(f"  Biospecimen (Sample) : {len(bio)} samples")

# Clean age column (remove ' yrs' if present)
clin['Age_num'] = pd.to_numeric(
    clin['Age at Diagnosis'].astype(str).str.replace(' yrs','',regex=False),
    errors='coerce'
)

print("\nGenerating plots...\n")

# ══════════════════════════════════════════════════════════════════════════
# PLOT 1 — Cases per Primary Site (horizontal bar)
# ══════════════════════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(10, 5))
site_counts = clin['Primary Site'].value_counts()
short_labels = [s.replace('Other and unspecified parts of ','')
                 .replace('Other and ill-defined sites in ','')
                 .title() for s in site_counts.index]
bars = ax.barh(short_labels, site_counts.values,
               color=PALETTE[:len(site_counts)], edgecolor='white', height=0.6)
for bar, val in zip(bars, site_counts.values):
    ax.text(val + 1, bar.get_y() + bar.get_height()/2,
            str(val), va='center', fontsize=10, fontweight='bold')
ax.set_xlabel('Number of Cases', fontsize=12)
ax.set_title('TCGA-HNSC: Cases per Primary Site', fontsize=14, fontweight='bold', pad=15)
ax.invert_yaxis()
ax.spines[['top','right']].set_visible(False)
ax.set_xlim(0, site_counts.max() + 18)
fig.tight_layout()
save(fig, '01_cases_per_primary_site.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 2 — Sample Type per Primary Site (grouped bar)
# ══════════════════════════════════════════════════════════════════════════
# Merge clinical + biospecimen on Case ID
merged = bio.merge(clin[['Case ID','Primary Site']], on='Case ID', how='left')
merged['Primary Site Short'] = merged['Primary Site'].str.replace(
    'Other and unspecified parts of ','',regex=False).str.replace(
    'Other and ill-defined sites in ','',regex=False).str.title()

site_sample = merged.groupby(['Primary Site Short','Sample Type']).size().unstack(fill_value=0)
keep_types  = ['Primary Tumor','Solid Tissue Normal','Metastatic']  # keep only these sample types if present
site_sample = site_sample[[c for c in keep_types if c in site_sample.columns]]

fig, ax = plt.subplots(figsize=(12, 6))
x      = range(len(site_sample))
width  = 0.25
colors = [C_TUMOR, C_NORMAL, '#F39C12']
for i, (col, color) in enumerate(zip(site_sample.columns, colors)):
    offset = (i - len(site_sample.columns)/2 + 0.5) * width
    bars = ax.bar([xi + offset for xi in x], site_sample[col],
                  width=width, label=col, color=color, edgecolor='white')
    for bar in bars:
        h = bar.get_height()
        if h > 0:
            ax.text(bar.get_x() + bar.get_width()/2, h + 0.5,
                    str(int(h)), ha='center', fontsize=8, fontweight='bold')
ax.set_xticks(list(x))
ax.set_xticklabels(site_sample.index, rotation=25, ha='right', fontsize=9)
ax.set_ylabel('Number of Samples', fontsize=12)
ax.set_title('TCGA-HNSC: Sample Type Distribution per Primary Site',
             fontsize=14, fontweight='bold', pad=15)
ax.legend(fontsize=10, framealpha=0.9)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
save(fig, '02_sample_type_per_primary_site.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 3 — Tumor vs Normal total count (donut)
# ══════════════════════════════════════════════════════════════════════════
tissue_counts = bio['Tissue Type'].value_counts()
fig, ax = plt.subplots(figsize=(6, 6))
wedge_colors = [C_TUMOR if 'Tumor' in k else C_NORMAL for k in tissue_counts.index]
wedges, texts, autotexts = ax.pie(
    tissue_counts.values,
    labels=None,
    autopct='%1.1f%%',
    colors=wedge_colors,
    startangle=90,
    pctdistance=0.75,
    wedgeprops=dict(width=0.5, edgecolor='white', linewidth=2)
)
for at in autotexts:
    at.set_fontsize(13); at.set_fontweight('bold'); at.set_color('white')
legend_patches = [mpatches.Patch(color=c, label=f'{l}  (n={v})')
                  for c, l, v in zip(wedge_colors, tissue_counts.index, tissue_counts.values)]
ax.legend(handles=legend_patches, loc='lower center',
          bbox_to_anchor=(0.5, -0.08), fontsize=11, framealpha=0.9)
ax.set_title('Tumor vs Normal Sample Distribution',
             fontsize=14, fontweight='bold', pad=20)
save(fig, '03_tumor_vs_normal_donut.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 4 — Gender distribution (pie)
# ══════════════════════════════════════════════════════════════════════════
gender = clin['Gender'].str.title().value_counts()
fig, ax = plt.subplots(figsize=(6, 6))
wedges, texts, autotexts = ax.pie(
    gender.values, labels=None, autopct='%1.1f%%',
    colors=[C_MALE, C_FEMALE],
    startangle=90, pctdistance=0.75,
    wedgeprops=dict(width=0.5, edgecolor='white', linewidth=2)
)
for at in autotexts:
    at.set_fontsize(13); at.set_fontweight('bold'); at.set_color('white')
legend_patches = [mpatches.Patch(color=c, label=f'{l}  (n={v})')
                  for c, l, v in zip([C_MALE, C_FEMALE], gender.index, gender.values)]
ax.legend(handles=legend_patches, loc='lower center',
          bbox_to_anchor=(0.5, -0.08), fontsize=11)
ax.set_title('Gender Distribution of OSCC Patients',
             fontsize=14, fontweight='bold', pad=20)
save(fig, '04_gender_distribution.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 5 — Age at Diagnosis distribution (histogram)
# ══════════════════════════════════════════════════════════════════════════
age_data = clin['Age_num'].dropna()
fig, ax  = plt.subplots(figsize=(9, 5))
n, bins, patches = ax.hist(age_data, bins=20, color=C_TUMOR,
                            edgecolor='white', alpha=0.85)
ax.axvline(age_data.mean(),   color='#1F3864', linestyle='--',
           linewidth=2, label=f'Mean: {age_data.mean():.1f} yrs')
ax.axvline(age_data.median(), color='#27AE60', linestyle='-.',
           linewidth=2, label=f'Median: {age_data.median():.1f} yrs')
ax.set_xlabel('Age at Diagnosis (years)', fontsize=12)
ax.set_ylabel('Number of Patients', fontsize=12)
ax.set_title('Age at Diagnosis Distribution', fontsize=14, fontweight='bold', pad=15)
ax.legend(fontsize=11)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
save(fig, '05_age_at_diagnosis_histogram.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 6 — AJCC Pathologic Stage (bar)
# ══════════════════════════════════════════════════════════════════════════
stage_order  = ['Stage 0','Stage I','Stage II','Stage III',
                'Stage IVA','Stage IVB','Stage IVC']
stage_counts = clin['AJCC Pathologic Stage'].value_counts()
stage_counts = stage_counts.reindex(
    [s for s in stage_order if s in stage_counts.index])

stage_colors = ['#AED6F1','#2980B9','#1A5276','#F39C12','#E67E22','#C0392B','#7B241C']
fig, ax = plt.subplots(figsize=(9, 5))
bars = ax.bar(stage_counts.index, stage_counts.values,
              color=stage_colors[:len(stage_counts)],
              edgecolor='white', width=0.6)
for bar, val in zip(bars, stage_counts.values):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.8,
            str(val), ha='center', fontsize=11, fontweight='bold')
ax.set_xlabel('AJCC Pathologic Stage', fontsize=12)
ax.set_ylabel('Number of Cases', fontsize=12)
ax.set_title('AJCC Pathologic Stage Distribution', fontsize=14, fontweight='bold', pad=15)
ax.spines[['top','right']].set_visible(False)
ax.set_ylim(0, stage_counts.max() + 12)
fig.tight_layout()
save(fig, '06_ajcc_stage_distribution.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 7 — Vital Status (Alive vs Dead) per Primary Site (stacked bar)
# ══════════════════════════════════════════════════════════════════════════
clin['Site Short'] = clin['Primary Site'].str.replace(
    'Other and unspecified parts of ','',regex=False).str.replace(
    'Other and ill-defined sites in ','',regex=False).str.title()

vs = clin.groupby(['Site Short','Vital Status']).size().unstack(fill_value=0)
fig, ax = plt.subplots(figsize=(11, 5))
vs.plot(kind='bar', stacked=True, ax=ax,
        color=[C_ALIVE, C_DEAD], edgecolor='white', width=0.6)
ax.set_xlabel('Primary Site', fontsize=12)
ax.set_ylabel('Number of Cases', fontsize=12)
ax.set_title('Vital Status per Primary Site', fontsize=14, fontweight='bold', pad=15)
ax.set_xticklabels(ax.get_xticklabels(), rotation=25, ha='right', fontsize=9)
ax.legend(title='Vital Status', fontsize=10)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
save(fig, '07_vital_status_per_site.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 8 — Treatment Type distribution (horizontal bar)
# ══════════════════════════════════════════════════════════════════════════
tx = clin['Treatment Type'].value_counts()
tx = tx[tx.index != 'Not Reported']
fig, ax = plt.subplots(figsize=(10, 5))
bars = ax.barh(tx.index, tx.values,
               color=PALETTE[:len(tx)], edgecolor='white', height=0.6)
for bar, val in zip(bars, tx.values):
    ax.text(val + 0.3, bar.get_y() + bar.get_height()/2,
            str(val), va='center', fontsize=10, fontweight='bold')
ax.set_xlabel('Number of Cases', fontsize=12)
ax.set_title('Treatment Type Distribution', fontsize=14, fontweight='bold', pad=15)
ax.invert_yaxis()
ax.spines[['top','right']].set_visible(False)
ax.set_xlim(0, tx.max() + 10)
fig.tight_layout()
save(fig, '08_treatment_type.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 9 — Race distribution (bar)
# ══════════════════════════════════════════════════════════════════════════
race = clin['Race'].str.title().value_counts()
race = race[~race.index.isin(['Not Reported','Unknown'])]
fig, ax = plt.subplots(figsize=(9, 5))
bars = ax.bar(race.index, race.values,
              color=PALETTE[:len(race)], edgecolor='white', width=0.5)
for bar, val in zip(bars, race.values):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
            str(val), ha='center', fontsize=11, fontweight='bold')
ax.set_xlabel('Race', fontsize=12)
ax.set_ylabel('Number of Patients', fontsize=12)
ax.set_title('Race Distribution of OSCC Patients', fontsize=14, fontweight='bold', pad=15)
ax.set_xticklabels(ax.get_xticklabels(), rotation=15, ha='right')
ax.spines[['top','right']].set_visible(False)
ax.set_ylim(0, race.max() + 20)
fig.tight_layout()
save(fig, '09_race_distribution.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 10 — Age at Diagnosis by Gender (box plot)
# ══════════════════════════════════════════════════════════════════════════
age_gender = clin[['Gender','Age_num']].dropna()
age_gender['Gender'] = age_gender['Gender'].str.title()
fig, ax = plt.subplots(figsize=(7, 5))
groups   = [age_gender[age_gender['Gender']==g]['Age_num'] for g in ['Male','Female']]
bp = ax.boxplot(groups, patch_artist=True, widths=0.4,
                medianprops=dict(color='white', linewidth=2))
for patch, color in zip(bp['boxes'], [C_MALE, C_FEMALE]):
    patch.set_facecolor(color); patch.set_alpha(0.8)
ax.set_xticks([1, 2]); ax.set_xticklabels(['Male', 'Female'], fontsize=12)
ax.set_ylabel('Age at Diagnosis (years)', fontsize=12)
ax.set_title('Age at Diagnosis by Gender', fontsize=14, fontweight='bold', pad=15)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
save(fig, '10_age_by_gender_boxplot.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 11 — Sample Preservation Method (pie)
# ══════════════════════════════════════════════════════════════════════════
pres = bio['Preservation Method'].value_counts()
fig, ax = plt.subplots(figsize=(6, 6))
wedges, texts, autotexts = ax.pie(
    pres.values, labels=None, autopct='%1.1f%%',
    colors=PALETTE[:len(pres)], startangle=90, pctdistance=0.75,
    wedgeprops=dict(width=0.5, edgecolor='white', linewidth=2)
)
for at in autotexts:
    at.set_fontsize(12); at.set_fontweight('bold'); at.set_color('white')
legend_patches = [mpatches.Patch(color=PALETTE[i], label=f'{l}  (n={v})')
                  for i, (l, v) in enumerate(zip(pres.index, pres.values))]
ax.legend(handles=legend_patches, loc='lower center',
          bbox_to_anchor=(0.5, -0.08), fontsize=10)
ax.set_title('Sample Preservation Method', fontsize=14, fontweight='bold', pad=20)
save(fig, '11_preservation_method.png')

# ══════════════════════════════════════════════════════════════════════════
# PLOT 12 — AJCC Stage by Gender (grouped bar)
# ══════════════════════════════════════════════════════════════════════════
stage_gender = clin.groupby(['AJCC Pathologic Stage','Gender']).size().unstack(fill_value=0)
stage_gender = stage_gender.reindex(
    [s for s in stage_order if s in stage_gender.index])
fig, ax = plt.subplots(figsize=(10, 5))
x     = range(len(stage_gender))
width = 0.35
for i, (col, color, label) in enumerate(
        zip(stage_gender.columns, [C_MALE, C_FEMALE], ['Male','Female'])):
    offset = (i - 0.5) * width
    bars = ax.bar([xi + offset for xi in x], stage_gender[col],
                  width=width, label=label, color=color, edgecolor='white', alpha=0.9)
    for bar in bars:
        h = bar.get_height()
        if h > 0:
            ax.text(bar.get_x() + bar.get_width()/2, h + 0.3,
                    str(int(h)), ha='center', fontsize=9, fontweight='bold')
ax.set_xticks(list(x))
ax.set_xticklabels(stage_gender.index, rotation=15, ha='right', fontsize=10)
ax.set_ylabel('Number of Cases', fontsize=12)
ax.set_title('AJCC Stage by Gender', fontsize=14, fontweight='bold', pad=15)
ax.legend(fontsize=11)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
save(fig, '12_ajcc_stage_by_gender.png')

# ══════════════════════════════════════════════════════════════════════════
print("\n" + "="*55)
print("  All 12 plots saved in folder:  TCGA_Plots/")
print("="*55)
print("""
  Plot list:
  01  Cases per Primary Site
  02  Sample Type per Primary Site (grouped bar)
  03  Tumor vs Normal — donut chart
  04  Gender Distribution — donut chart
  05  Age at Diagnosis — histogram
  06  AJCC Pathologic Stage — bar chart
  07  Vital Status per Primary Site — stacked bar
  08  Treatment Type — horizontal bar
  09  Race Distribution — bar chart
  10  Age at Diagnosis by Gender — box plot
  11  Sample Preservation Method — donut chart
  12  AJCC Stage by Gender — grouped bar
""")
