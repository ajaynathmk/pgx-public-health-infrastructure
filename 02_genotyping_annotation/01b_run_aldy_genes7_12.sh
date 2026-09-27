#!/bin/bash

# ==========================================
# Configuration & Paths
# ==========================================
PROJECT_DIR="/mnt/d/pgx_proj"
BAM_BASE_DIR="$PROJECT_DIR/Raw_Data/BAMs"
ALDY_OUT_BASE="$PROJECT_DIR/Results/Aldy"
LOG_DIR="$PROJECT_DIR/Logs/Aldy"

GENES=(
    "CYP2C9"
    "SLCO1B1"
    "CYP2B6"
    "CYP3A5"
    "CYP4F2"
    "NAT2"
)

THREADS=4

echo "🧬 Starting New 6-Gene Aldy 4.x Genotyping Pipeline..."
mkdir -p "$ALDY_OUT_BASE" "$LOG_DIR"

# ==========================================
# Aldy 4.x Genotyping Function
# ==========================================
run_aldy_advanced() {
    local bam_file="$1"
    local gene="$2"
    local out_dir="$3"

    local filename
    filename=$(basename -- "$bam_file")
    local sample_id
    sample_id=$(echo "$filename" | cut -d'.' -f1 | cut -d'_' -f1)

    local out_file="$out_dir/${sample_id}_${gene}.tsv"
    local log_file="$out_dir/${sample_id}_${gene}.log"

    # Safe Resume
    if [[ -f "$out_file" && -s "$out_file" ]]; then
        return
    fi

    # -------------------------------------------------------
    # CN-neutral regions — inside new BAM slice windows
    # (Aldy internal coords ± 3000bp, rounded)
    #
    # Slice windows:
    #   CYP2C9   chr10:94930000-94995000
    #   SLCO1B1  chr12:21123000-21245000
    #   CYP2B6   chr19:40983000-41023000
    #   CYP3A5   chr7:99643000-99688000
    #   CYP4F2   chr19:15873000-15906000
    #   NAT2     chr8:18383000-18406000
    #
    # CN regions are at the upstream edge of each slice,
    # outside the gene body itself.
    # -------------------------------------------------------
    local cn_region=""
    case "$gene" in
        CYP2C9)   cn_region="chr10:94930000-94933000" ;;
        SLCO1B1)  cn_region="chr12:21123000-21126000" ;;
        CYP2B6)   cn_region="chr19:40983000-40986000" ;;
        CYP3A5)   cn_region="chr7:99643000-99646000"  ;;
        CYP4F2)   cn_region="chr19:15873000-15876000" ;;
        NAT2)     cn_region="chr8:18383000-18386000"  ;;
    esac

    aldy genotype \
        -p illumina \
        -g "$gene" \
        --genome hg38 \
        -n "$cn_region" \
        --param novel=True \
        -o "$out_file" \
        "$bam_file" \
        > "$log_file" 2>&1

    local exit_code=$?

    if [[ $exit_code -eq 0 && -s "$out_file" ]]; then
        cp "$log_file" "$LOG_DIR/${sample_id}_${gene}.log"
        rm -f "$log_file"
        echo "[OK]   $sample_id  $gene"
    else
        echo "[FAIL] $sample_id $gene (exit $exit_code) — see $log_file" \
            | tee -a "$LOG_DIR/failed_runs.txt" >&2
        [[ ! -s "$out_file" ]] && rm -f "$out_file"
    fi
}

export -f run_aldy_advanced
export LOG_DIR

# ==========================================
# Execution Loop
# ==========================================
for current_gene in "${GENES[@]}"; do
    echo "--------------------------------------------------"
    echo "🚀 Processing: $current_gene"

    GENE_ALDY_OUT="$ALDY_OUT_BASE/$current_gene"
    mkdir -p "$GENE_ALDY_OUT"

    bam_count=$(find "$BAM_BASE_DIR/$current_gene" -name "*.bam" | wc -l)
    echo "   Found $bam_count BAM files"

    find "$BAM_BASE_DIR/$current_gene" -name "*.bam" \
        | parallel --jobs "$THREADS" --progress \
            run_aldy_advanced {} "$current_gene" "$GENE_ALDY_OUT"

    ok_count=$(find "$GENE_ALDY_OUT" -name "*_${current_gene}.tsv" -size +0c | wc -l)
    fail_count=$(grep -c "$current_gene" "$LOG_DIR/failed_runs.txt" 2>/dev/null || true)
    echo "✅ $current_gene done — OK: $ok_count | Failed: $fail_count"
done

echo "--------------------------------------------------"
total_fail=$(wc -l < "$LOG_DIR/failed_runs.txt" 2>/dev/null || echo 0)
echo "🎉 All 6 new genes complete! Results → $ALDY_OUT_BASE"
echo "   Total failed runs: $total_fail"
[[ "$total_fail" -gt 0 ]] && echo "   Review: $LOG_DIR/failed_runs.txt"