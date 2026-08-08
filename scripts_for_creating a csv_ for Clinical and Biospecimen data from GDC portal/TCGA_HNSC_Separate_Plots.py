import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import warnings
warnings.filterwarnings('ignore')

# Styling
sns.set_style('whitegrid')
plt.rcParams['font.size'] = 11

# Load data
clinical_path = 'TCGA-HNSC 250 cases/TCGA_HNSC_Clinical_Data_New.xlsx'
biospecimen_path = 'TCGA-HNSC 250 cases/TCGA_HNSC_Biospecimen_Data_New.xlsx'
df_clinical = pd.read_excel(clinical_path, sheet_name='Clinical Master')
df_biospecimen = pd.read_excel(biospecimen_path, sheet_name='Sample')

print('✓ Data loaded successfully')
print(f'  Clinical cases: {len(df_clinical)}')
print(f'  Biospecimen samples: {len(df_biospecimen)}')

# Plot 1: Tumor vs Normal Sample Count
sample_type_counts = df_biospecimen['Sample Type'].value_counts()
# Remove 'Blood Derived Normal' from the plot
sample_type_counts = sample_type_counts.drop('Blood Derived Normal', errors='ignore')
fig, ax = plt.subplots(figsize=(12, 8))
# Dynamic small color list matching the number of categories
colors = ['#d73027', '#4575b4', '#2ca02c'][:len(sample_type_counts)]
sample_type_counts.plot(kind='bar', ax=ax, color=colors, edgecolor='black', linewidth=1.5)
ax.set_title('Sample Type Distribution\n(Tumor vs Normal)', fontsize=18, fontweight='bold', pad=15)
ax.set_xlabel('Sample Type', fontsize=14, fontweight='bold')
ax.set_ylabel('Number of Samples', fontsize=14, fontweight='bold')
ax.tick_params(axis='x', rotation=45)
ax.grid(axis='y', alpha=0.3)

total_samples = sample_type_counts.sum()
for i, v in enumerate(sample_type_counts):
    pct = v / total_samples * 100
    ax.text(i, v + 10, f'{v}\n({pct:.1f}%)', ha='center', va='bottom', fontweight='bold', fontsize=11)

fig.tight_layout()
fig.savefig('TCGA_HNSC_Sample_Type_Distribution.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print('✓ Saved TCGA_HNSC_Sample_Type_Distribution.png')

# Plot 2: Tissue Type Distribution (Tumor vs Normal)
tissue_type_counts = df_biospecimen['Tissue Type'].value_counts()
fig, ax = plt.subplots(figsize=(10, 7))
colors = ['#d73027', '#4575b4']
tissue_type_counts.plot(kind='bar', ax=ax, color=colors, edgecolor='black', linewidth=1.5)
ax.set_title('Biospecimen Tissue Type Distribution\n(Tumor vs Normal)', fontsize=18, fontweight='bold', pad=15)
ax.set_xlabel('Tissue Type', fontsize=14, fontweight='bold')
ax.set_ylabel('Number of Samples', fontsize=14, fontweight='bold')
ax.tick_params(axis='x', rotation=0)
ax.grid(axis='y', alpha=0.3)

total_tissue_samples = tissue_type_counts.sum()
for i, v in enumerate(tissue_type_counts):
    pct = v / total_tissue_samples * 100
    ax.text(i, v + 10, f'{v}\n({pct:.1f}%)', ha='center', va='bottom', fontweight='bold', fontsize=11)

fig.tight_layout()
fig.savefig('TCGA_HNSC_Biospecimen_Tissue_Type_Distribution.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print('✓ Saved TCGA_HNSC_Biospecimen_Tissue_Type_Distribution.png')

# Plot 3: Top 8 Primary Sites
primary_site_counts = df_clinical['Primary Site'].value_counts().head(8)
fig, ax = plt.subplots(figsize=(12, 8))
colors = plt.cm.RdYlBu_r(np.linspace(0.2, 0.8, len(primary_site_counts)))
primary_site_counts.plot(kind='barh', ax=ax, color=colors, edgecolor='black', linewidth=1.2)
ax.set_title('Primary Sites', fontsize=18, fontweight='bold', pad=15)
ax.set_xlabel('Number of Cases', fontsize=14, fontweight='bold')
ax.set_ylabel('Primary Site', fontsize=14, fontweight='bold')
ax.invert_yaxis()
ax.grid(axis='x', alpha=0.3)
for i, v in enumerate(primary_site_counts):
    ax.text(v + 0.5, i, str(v), va='center', fontweight='bold', fontsize=11)

fig.tight_layout()
fig.savefig('TCGA_HNSC_Top_8_Primary_Sites.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print('✓ Saved TCGA_HNSC_Top_8_Primary_Sites.png')

# Plot 3: Gender Distribution
gender_counts = df_clinical['Gender'].value_counts()
fig, ax = plt.subplots(figsize=(10, 7))
colors = ['#1f77b4', '#ff7f0e']
gender_counts.plot(kind='bar', ax=ax, color=colors[:len(gender_counts)], edgecolor='black', linewidth=1.5)
ax.set_title('Gender Distribution', fontsize=18, fontweight='bold', pad=15)
ax.set_xlabel('Gender', fontsize=14, fontweight='bold')
ax.set_ylabel('Number of Cases', fontsize=14, fontweight='bold')
ax.tick_params(axis='x', rotation=45)
ax.grid(axis='y', alpha=0.3)
for i, v in enumerate(gender_counts):
    pct = v / len(df_clinical) * 100
    ax.text(i, v + 3, f'{v}\n({pct:.1f}%)', ha='center', va='bottom', fontweight='bold', fontsize=11)

fig.tight_layout()
fig.savefig('TCGA_HNSC_Gender_Distribution.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print('✓ Saved TCGA_HNSC_Gender_Distribution.png')

# Plot 4: Vital Status Distribution
vital_status_counts = df_clinical['Vital Status'].value_counts()
fig, ax = plt.subplots(figsize=(10, 7))
vital_status_counts.plot(kind='bar', ax=ax, color=['#2ca02c', '#d62728'][:len(vital_status_counts)], edgecolor='black', linewidth=1.5)
ax.set_title('Vital Status Distribution', fontsize=18, fontweight='bold', pad=15)
ax.set_xlabel('Vital Status', fontsize=14, fontweight='bold')
ax.set_ylabel('Number of Cases', fontsize=14, fontweight='bold')
ax.tick_params(axis='x', rotation=45)
ax.grid(axis='y', alpha=0.3)
for i, v in enumerate(vital_status_counts):
    pct = v / len(df_clinical) * 100
    ax.text(i, v + 3, f'{v}\n({pct:.1f}%)', ha='center', va='bottom', fontweight='bold', fontsize=11)

fig.tight_layout()
fig.savefig('TCGA_HNSC_Vital_Status_Distribution.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print('✓ Saved TCGA_HNSC_Vital_Status_Distribution.png')

# Plot 5: Age at Diagnosis Distribution
age_data = pd.to_numeric(df_clinical['Age at Diagnosis'], errors='coerce').dropna()
fig, ax = plt.subplots(figsize=(12, 8))
ax.hist(age_data, bins=15, color='#9467bd', edgecolor='black', linewidth=1.2, alpha=0.7)
ax.set_title('Age at Diagnosis Distribution', fontsize=18, fontweight='bold', pad=15)
ax.set_xlabel('Age (years)', fontsize=14, fontweight='bold')
ax.set_ylabel('Number of Cases', fontsize=14, fontweight='bold')
ax.grid(axis='y', alpha=0.3)
mean_age = age_data.mean()
median_age = age_data.median()
ax.axvline(mean_age, color='red', linestyle='--', linewidth=2, label=f'Mean: {mean_age:.1f}')
ax.axvline(median_age, color='green', linestyle='--', linewidth=2, label=f'Median: {median_age:.1f}')
ax.legend(fontsize=11)

fig.tight_layout()
fig.savefig('TCGA_HNSC_Age_at_Diagnosis_Distribution.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print('✓ Saved TCGA_HNSC_Age_at_Diagnosis_Distribution.png')

# Plot 6: Top 8 Primary Sites by Sample Type (Primary Tumor vs Solid Tissue Normal)
merged_df = df_biospecimen.merge(df_clinical[['Case ID', 'Primary Site']], on='Case ID', how='left')
top_sites = df_clinical['Primary Site'].value_counts().head(8).index.tolist()

# Prepare counts per site: Primary Tumor and Solid Tissue Normal (specimen type contains 'Solid')
primary_counts = []
solid_normal_counts = []
for site in top_sites:
    sub = merged_df[merged_df['Primary Site'] == site]
    primary_ct = sub[sub['Sample Type'].fillna('').str.contains('Primary Tumor', na=False)].shape[0]
    solid_normal_ct = sub[(sub['Sample Type'].fillna('').str.contains('Normal', na=False)) & (sub['Specimen Type'].fillna('').str.contains('Solid', na=False))].shape[0]
    primary_counts.append(primary_ct)
    solid_normal_counts.append(solid_normal_ct)

fig, ax = plt.subplots(figsize=(14, 10))
bar_width = 0.35
x = np.arange(len(top_sites))
ax.bar(x - bar_width/2, primary_counts, width=bar_width, color='#d73027', edgecolor='black', label='Primary Tumor')
ax.bar(x + bar_width/2, solid_normal_counts, width=bar_width, color='#4575b4', edgecolor='black', label='Solid Tissue Normal')

ax.set_title('Primary Sites by Sample Type', fontsize=18, fontweight='bold', pad=15)
ax.set_xlabel('Primary Site', fontsize=14, fontweight='bold')
ax.set_ylabel('Number of Samples', fontsize=14, fontweight='bold')
ax.set_xticks(x)
ax.set_xticklabels(top_sites, rotation=65, ha='right')
ax.grid(axis='y', alpha=0.3)
ax.legend(fontsize=12)

for i in range(len(top_sites)):
    ax.text(x[i] - bar_width/2, primary_counts[i] + 2, str(primary_counts[i]), ha='center', va='bottom', fontsize=10, fontweight='bold')
    ax.text(x[i] + bar_width/2, solid_normal_counts[i] + 2, str(solid_normal_counts[i]), ha='center', va='bottom', fontsize=10, fontweight='bold')

fig.tight_layout()
fig.savefig('TCGA_HNSC_Top_8_Primary_Sites_By_Sample_Type_SolidNormal.png', dpi=300, bbox_inches='tight')
plt.close(fig)
print('✓ Saved TCGA_HNSC_Top_8_Primary_Sites_By_Sample_Type_SolidNormal.png')

# Summary
print('\nAll plots generated separately:')
print('  - TCGA_HNSC_Sample_Type_Distribution.png')
print('  - TCGA_HNSC_Biospecimen_Tissue_Type_Distribution.png')
print('  - TCGA_HNSC_Top_8_Primary_Sites.png')
print('  - TCGA_HNSC_Gender_Distribution.png')
print('  - TCGA_HNSC_Vital_Status_Distribution.png')
print('  - TCGA_HNSC_Age_at_Diagnosis_Distribution.png')
print('  - TCGA_HNSC_Top_8_Primary_Sites_By_Sample_Type.png')
