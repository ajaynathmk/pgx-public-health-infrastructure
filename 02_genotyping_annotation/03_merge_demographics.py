import pandas as pd
import os

# ==========================================
# Configuration & Paths
# ==========================================
ANNOTATED_FILE = "/mnt/d/pgx_proj/Results/Aldy/Combined_result/Master_Aldy_Dataset_12genes.tsv"
DEMOGRAPHICS_FILE = "/mnt/d/pgx_proj/Metadata/1000G_Master_Metadata.tsv" 

OUTPUT_DIR = "/mnt/d/pgx_proj/Results/Demographics"
os.makedirs(OUTPUT_DIR, exist_ok=True)
OUTPUT_FILE = os.path.join(OUTPUT_DIR, "Final_Dataset_with_Demographics_12_genes_final.tsv")

print("🌍 Starting Strict Population Demographics Integration...")

# ==========================================
# 1. Load the Datasets
# ==========================================
print(f"📥 Loading Annotated Dataset...")
main_df = pd.read_csv(ANNOTATED_FILE, sep='\t')

print(f"📥 Loading Demographics...")
demo_df = pd.read_csv(DEMOGRAPHICS_FILE, sep='\t')

# Handle "Sample name" vs "Sample_ID" header differences
demo_sample_col = 'Sample name' if 'Sample name' in demo_df.columns else 'Sample_ID'

# 🛑 THE STRICT FILTER
# We explicitly tell Pandas to throw away everything EXCEPT the ID and the 3 exact columns you want.
print("✂️ Stripping down to strictly Sex and Population Codes...")
columns_to_keep = [demo_sample_col, 'Sex', 'Population code', 'Superpopulation code']
demo_df = demo_df[columns_to_keep]

# ==========================================
# 2. Clean and Standardize the Sample IDs
# ==========================================
print("🧹 Standardizing Sample IDs for accurate merging...")

sample_col = '#Sample' if '#Sample' in main_df.columns else 'Sample'
main_df['Sample_ID_Match'] = main_df[sample_col].astype(str).str.split('_').str[0]
demo_df[demo_sample_col] = demo_df[demo_sample_col].astype(str).str.strip()

# ==========================================
# 3. Execute the Merge
# ==========================================
print("🧬 Merging Demographics...")

final_df = pd.merge(
    main_df,
    demo_df,
    left_on='Sample_ID_Match',
    right_on=demo_sample_col,
    how='left' 
)

# ==========================================
# 4. Cleanup and Save
# ==========================================
# Drop the temporary matching columns
final_df.drop(columns=['Sample_ID_Match', demo_sample_col], inplace=True, errors='ignore')

# Reorder columns to pin the 3 demographic fields exactly where you want them
demographic_cols = ['Sex', 'Population code', 'Superpopulation code']
cols = final_df.columns.tolist()

for col in demographic_cols:
    if col in cols:
        cols.remove(col)

# Insert right after Sample and Gene (Positions 3, 4, and 5)
new_col_order = cols[:2] + demographic_cols + cols[2:]
final_df = final_df[new_col_order]

# Save the final file
final_df.to_csv(OUTPUT_FILE, sep='\t', index=False, na_rep='NaN')

print(f"✅ Success! Strict demographic filter applied.")
print(f"📊 Final streamlined file saved to '{OUTPUT_FILE}'.")