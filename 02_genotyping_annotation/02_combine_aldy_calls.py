import os
import glob
import re
import pandas as pd

# ==========================================
# Configuration & Paths
# ==========================================
BASE_DIR = "/mnt/d/pgx_proj/Results/Aldy"
GENES = [
    # Original 6
    "DPYD", "UGT1A1", "TPMT", "CYP2C19", "NUDT15", "CYP2D6",
    # New 6
    "CYP2C9", "SLCO1B1", "CYP2B6", "CYP3A5", "CYP4F2", "NAT2"
]

# Output directory & file
OUTPUT_DIR = os.path.join(BASE_DIR, "Combined_result")
os.makedirs(OUTPUT_DIR, exist_ok=True)
OUTPUT_FILE = os.path.join(OUTPUT_DIR, "Master_Aldy_Dataset_12genes_final.tsv")

all_dataframes = []
gene_summary = {}

print(f"🧬 Starting Smart Parser for {len(GENES)} genes...")

# ==========================================
# 1. The Multi-Gene Loop
# ==========================================
for gene in GENES:
    gene_dir = os.path.join(BASE_DIR, gene)
    file_pattern = os.path.join(gene_dir, "*.tsv")

    if not os.path.exists(gene_dir):
        print(f"⚠️  Directory not found: {gene_dir} — skipping")
        continue

    tsv_files = glob.glob(file_pattern)
    print(f"📂 Processing {gene}: Found {len(tsv_files)} files.")
    gene_summary[gene] = {"found": len(tsv_files), "parsed": 0, "errors": 0}

    for filepath in tsv_files:
        # Skip completely empty/corrupted files
        if os.path.getsize(filepath) == 0:
            gene_summary[gene]["errors"] += 1
            continue

        sample_id = os.path.basename(filepath).split('_')[0]
        parsed_rows = []

        try:
            with open(filepath, 'r') as file:
                lines = file.readlines()

            if not lines:
                continue

            # 1. Extract Headers securely
            header_line = lines[0].strip()
            if header_line.startswith('#'):
                header_line = header_line[1:]
            headers = header_line.split('\t')

            # 2. Tracking Variables for interleaved metadata
            current_cpic = "Unknown"
            current_score = "N/A"
            current_diplotype = "Unknown"

            # 3. Read Line-by-Line
            for line in lines[1:]:
                line = line.strip()
                if not line:
                    continue

                # If we hit a new Solution, update our trackers
                if line.startswith('#Solution'):
                    # Extract CPIC Phenotype
                    cpic_match = re.search(r'cpic=([^;]+)', line)
                    current_cpic = cpic_match.group(1).strip() if cpic_match else "Unknown"

                    # Extract CPIC Score
                    score_match = re.search(r'(?:cpic_score|cpic score|score)=([^;]+)', line, re.IGNORECASE)
                    current_score = score_match.group(1).strip() if score_match else "N/A"

                    # Extract Diplotype
                    dip_match = re.search(r'#Solution \d+:\s*([^;]+)', line)
                    if dip_match:
                        raw_dip = dip_match.group(1).strip()
                        current_diplotype = raw_dip.replace(", ", "/").replace(",", "/")

                # If it's a data row, map the tracked metadata to it
                elif not line.startswith('#'):
                    row_data = line.split('\t')

                    # Safely map columns
                    row_dict = dict(zip(headers, row_data))

                    # Inject custom data
                    row_dict['CPIC_Feature'] = current_cpic
                    row_dict['CPIC_Score'] = current_score
                    row_dict['Diplotype'] = current_diplotype
                    row_dict['Gene'] = gene
                    row_dict['Sample'] = sample_id

                    parsed_rows.append(row_dict)

            # 4. Wildtype Catch
            if len(parsed_rows) == 0:
                dummy_row = {col: pd.NA for col in headers}
                dummy_row['CPIC_Feature'] = current_cpic
                dummy_row['CPIC_Score'] = current_score
                dummy_row['Diplotype'] = current_diplotype
                dummy_row['Gene'] = gene
                dummy_row['Sample'] = sample_id

                if 'SolutionID' in dummy_row:
                    dummy_row['SolutionID'] = 1

                parsed_rows.append(dummy_row)

            df = pd.DataFrame(parsed_rows)
            all_dataframes.append(df)
            gene_summary[gene]["parsed"] += 1

        except Exception as e:
            print(f"❌ Error processing {filepath}: {e}")
            gene_summary[gene]["errors"] += 1

# ==========================================
# 2. Concatenation & Master Column Sorting
# ==========================================
if all_dataframes:
    print("\n🧹 Compiling and sorting the master dataset...")
    combined_df = pd.concat(all_dataframes, ignore_index=True)

    # Convert CPIC Score to numeric
    if 'CPIC_Score' in combined_df.columns:
        combined_df['CPIC_Score'] = pd.to_numeric(combined_df['CPIC_Score'], errors='coerce')

    # Standardize empty phenotypes
    if 'CPIC_Feature' in combined_df.columns:
        combined_df['CPIC_Feature'] = combined_df['CPIC_Feature'].replace(
            ['Unknown', 'N/A', '', None], 'Unspecified'
        )

    # Column reordering
    cols = combined_df.columns.tolist()

    front_cols = ['Sample', 'Gene', 'Diplotype']
    for col in front_cols:
        if col in cols:
            cols.remove(col)

    back_cols = ['CPIC_Feature', 'CPIC_Score']
    for col in back_cols:
        if col in cols:
            cols.remove(col)

    final_column_order = front_cols + cols + back_cols
    combined_df = combined_df[final_column_order]

    # Keep only Solution 1
    combined_df = combined_df[combined_df['SolutionID'].astype(str) == '1']

    # Save
    combined_df.to_csv(OUTPUT_FILE, sep='\t', index=False, na_rep='NaN')

    print(f"\n✅ Success! Master dataset saved to: {OUTPUT_FILE}")
    print(f"📊 Total Rows: {len(combined_df)}")
    print(f"🧬 Unique Samples: {combined_df['Sample'].nunique()}")
    print(f"🔬 Genes processed: {combined_df['Gene'].nunique()}")

    # Per-gene summary
    print("\n📋 Per-gene summary:")
    for gene in GENES:
        if gene in gene_summary:
            s = gene_summary[gene]
            sample_count = combined_df[combined_df['Gene'] == gene]['Sample'].nunique()
            print(f"  {gene:<10} — Files: {s['found']} | Parsed: {s['parsed']} | Errors: {s['errors']} | Samples in output: {sample_count}")

else:
    print("❌ No TSV files were found to process.")