#!/bin/bash

# ==========================================
# Configuration & Paths
# ==========================================
PROJECT_DIR="/mnt/d/pgx_proj"
BAM_BASE_DIR="$PROJECT_DIR/Raw_Data/BAMs"
ALDY_OUT_BASE="$PROJECT_DIR/Results/Aldy"

# The 6-Gene Cohort
GENES=("DPYD" "UGT1A1" "TPMT" "CYP2C19" "NUDT15" "CYP2D6")

# Aldy can be RAM-heavy. 4 threads is the sweet spot for a 16GB machine.
THREADS=1

echo "🧬 Starting Multi-Gene Aldy Genotyping Pipeline..."
mkdir -p "$ALDY_OUT_BASE"

# ==========================================
# The Advanced Aldy Function
# ==========================================
run_aldy_advanced() {
    local bam_file=$1
    local gene=$2
    local out_dir=$3
    
    # Bulletproof Sample ID extraction (works for HG00096.bam or HG00096_CYP2D6.bam)
    local filename=$(basename -- "$bam_file")
    local sample_id=$(echo "$filename" | cut -d'.' -f1 | cut -d'_' -f1)
    
    local out_file="$out_dir/${sample_id}_${gene}.tsv"
    local log_file="$out_dir/${sample_id}_${gene}_error.log"

    # Skip if already successfully processed (Safe Resume feature)
    if [ -f "$out_file" ] && [ -s "$out_file" ]; then
        return
    fi

    # Run Aldy
    # -p illumina: Optimized for WGS data
    # --param novel=True: Enables discovery of uncatalogued star alleles
    aldy genotype -p illumina \
                  -g "$gene" \
                  "$bam_file" \
                  -o "$out_file" \
                  --param novel=True > "$log_file" 2>&1

    # Clean up error logs if the run was completely successful
    if [ $? -eq 0 ]; then
        rm -f "$log_file"
    fi
}

# Export the function so 'parallel' can see it
export -f run_aldy_advanced

# ==========================================
# Execution Loop
# ==========================================
for current_gene in "${GENES[@]}"; do
    echo "--------------------------------------------------"
    echo "🚀 Processing Target: $current_gene"
    
    GENE_ALDY_OUT="$ALDY_OUT_BASE/$current_gene"
    mkdir -p "$GENE_ALDY_OUT"
    
    # We pipe the BAM files directly into GNU Parallel
    find "$BAM_BASE_DIR/$current_gene" -name "*.bam" | \
    parallel --jobs $THREADS --progress run_aldy_advanced {} "$current_gene" "$GENE_ALDY_OUT"
    
    echo "✅ $current_gene analysis complete!"
done

echo "--------------------------------------------------"
echo "🎉 ALL 6 GENES COMPLETE! Results are saved in $ALDY_OUT_BASE"