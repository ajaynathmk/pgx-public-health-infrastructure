import pandas as pd
import os

# ==========================================
# Configuration & Paths (WSL Formatted)
# ==========================================
ALDY_FILE = "/mnt/d/pgx_proj/Results/Demographics/Final_Dataset_with_Demographics_12_genes.tsv"
VEP_BASE_DIR = "/mnt/d/pgx_proj/Results/VEP"

# Final Destination
OUTPUT_DIR = "/mnt/d/pgx_proj/Results/Final"
os.makedirs(OUTPUT_DIR, exist_ok=True)
OUTPUT_FILE = os.path.join(OUTPUT_DIR, "Final_Annotated_Dataset_all_info_vep_12genes.tsv")

GENES = [
    # Original 6
    "DPYD", "UGT1A1", "TPMT", "CYP2C19", "NUDT15", "CYP2D6",
    # New 6
    "CYP2C9", "SLCO1B1", "CYP2B6", "CYP3A5", "CYP4F2", "NAT2"
]

print("🧬 Starting Ultimate VEP Annotation Merge (12 Genes)...")

# ==========================================
# 1. Load Master Aldy Dataset
# ==========================================
print(f"📥 Loading Master Aldy dataset...")
aldy_df = pd.read_csv(ALDY_FILE, sep='\t')
aldy_df['Location'] = aldy_df['Location'].astype(str).str.replace(r'\.0$', '', regex=True)
print(f"   Loaded {len(aldy_df)} rows, {aldy_df['Gene'].nunique()} genes")

# ==========================================
# 2. Build the Master VEP Reference Database
# ==========================================
vep_dfs = []

for gene in GENES:
    vep_file = os.path.join(VEP_BASE_DIR, gene, f"{gene}_Full_Annotation.tsv")

    if not os.path.exists(vep_file):
        print(f"⚠️  WARNING: {vep_file} not found. Skipping {gene}...")
        continue

    print(f"📥 Processing VEP dataset for {gene}...")

    vep_header_row = 0
    with open(vep_file, "r") as f:
        for i, line in enumerate(f):
            if line.startswith("#Uploaded_variation"):
                vep_header_row = i
                break

    vep_df = pd.read_csv(vep_file, sep='\t', skiprows=vep_header_row, low_memory=False)
    vep_df.rename(columns={'#Uploaded_variation': 'Uploaded_variation'}, inplace=True)

    vep_df['Extracted_Position'] = vep_df['Location'].astype(str).str.extract(r':(\d+)')
    vep_df_unique = vep_df.drop_duplicates(subset=['Uploaded_variation'], keep='first')

    # Full column set
    desired_vep_cols = [
        'Uploaded_variation', 'Extracted_Position', 'Existing_variation',
        'SYMBOL', 'BIOTYPE', 'Consequence', 'IMPACT',
        'HGVSc', 'HGVSp', 'Amino_acids', 'Codons',
        'SIFT', 'PolyPhen',
        'AF', 'AFR_AF', 'AMR_AF', 'EAS_AF', 'EUR_AF', 'SAS_AF',
        'gnomADe_AF', 'gnomADg_AF', 'MAX_AF', 'MAX_AF_POPS',
        'CLIN_SIG', 'SOMATIC', 'PHENO', 'PUBMED'
    ]

    available_vep_cols = [col for col in desired_vep_cols if col in vep_df_unique.columns]
    vep_clean_df = vep_df_unique[available_vep_cols]
    vep_dfs.append(vep_clean_df)
    print(f"   {gene}: {len(vep_clean_df)} unique variants loaded")

if not vep_dfs:
    print("❌ No VEP files found. Please check your paths.")
    exit()

print("\n🧩 Combining all VEP annotations into a single Master Reference...")
master_vep_df = pd.concat(vep_dfs, ignore_index=True)
master_vep_df = master_vep_df.drop_duplicates(subset=['Uploaded_variation'])
print(f"   Master VEP reference: {len(master_vep_df)} unique variants across {len(GENES)} genes")

# ==========================================
# 3. Execute the Two-Pass Merge
# ==========================================
vep_annotation_cols = [c for c in master_vep_df.columns if c not in ['Uploaded_variation', 'Extracted_Position', 'Existing_variation']]

# PASS 1: Merge on dbSNP
print("\n🔄 Pass 1: Merging known variants via dbSNP...")
merged_df = pd.merge(
    aldy_df,
    master_vep_df.drop(columns=['Extracted_Position']),
    left_on='dbSNP',
    right_on='Existing_variation',
    how='left'
)
pass1_hits = merged_df['Consequence'].notna().sum()
print(f"   Pass 1 matched: {pass1_hits} rows")

# PASS 2: Coordinate Rescue for Novel Variants
print("🚑 Pass 2: Rescuing novel variants via Genomic Coordinates...")
needs_rescue = merged_df['Consequence'].isna() & merged_df['Location'].notna() & (merged_df['Location'] != 'nan')
print(f"   Rows needing rescue: {needs_rescue.sum()}")

rescued_df = pd.merge(
    merged_df[needs_rescue].drop(columns=['Existing_variation'] + vep_annotation_cols, errors='ignore'),
    master_vep_df.drop(columns=['Uploaded_variation', 'Existing_variation']),
    left_on='Location',
    right_on='Extracted_Position',
    how='left'
)

merged_df.update(rescued_df)
pass2_hits = merged_df['Consequence'].notna().sum() - pass1_hits
print(f"   Pass 2 rescued: {pass2_hits} additional rows")

# ==========================================
# 4. Final Cleanup & Save
# ==========================================
columns_to_drop = ['Uploaded_variation', 'Extracted_Position', 'Existing_variation']
merged_df.drop(columns=[c for c in columns_to_drop if c in merged_df.columns], inplace=True)

# Pin VEP columns to the right side
cols = merged_df.columns.tolist()
for col in vep_annotation_cols:
    if col in cols:
        cols.remove(col)
merged_df = merged_df[cols + vep_annotation_cols]

merged_df.to_csv(OUTPUT_FILE, sep='\t', index=False, na_rep='NaN')

print(f"\n✅ Success! Master Annotated Dataset saved to '{OUTPUT_FILE}'")
print(f"📊 Total Rows: {len(merged_df)}")
print(f"🧬 Unique Samples: {merged_df['Sample'].nunique()}")
print(f"🔬 Unique Genes: {merged_df['Gene'].nunique()}")
print(f"📋 Total Columns: {len(merged_df.columns)}")

# Per-gene annotation summary
print("\n📋 Per-gene annotation coverage:")
for gene in GENES:
    gene_rows = merged_df[merged_df['Gene'] == gene]
    annotated = gene_rows['Consequence'].notna().sum()
    total = len(gene_rows)
    pct = round(annotated * 100 / total, 1) if total > 0 else 0
    print(f"  {gene:<10} — {annotated}/{total} rows annotated ({pct}%)")