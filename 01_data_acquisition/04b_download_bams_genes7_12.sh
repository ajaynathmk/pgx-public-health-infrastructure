#!/bin/bash

# ==========================================
# Re-Download Script — Correct Aldy Coordinates
# 3000bp padding on each side of Aldy's internal gene coordinates
# ==========================================
BASE_DIR="/mnt/d/pgx_proj/Raw_Data/BAMs"
REF_FA="/mnt/d/pgx_proj/Reference/BAM_Reference_Genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
URL_LIST="/mnt/d/pgx_proj/Reference/BAM_Reference_Genome/urls.txt"
CRAI_CACHE="/mnt/d/pgx_proj/Reference/CRAI_Cache"
LOG_DIR="/mnt/d/pgx_proj/Logs"

JOBS=3
SAM_THREADS=8

# ==========================================
# Corrected Coordinates (Aldy internal ± 3000bp)
# ==========================================
# CYP2C9  chr10: 94933158-94992092  → 94930158-94995092
# CYP4F2  chr19: 15876024-15903075  → 15873024-15906075
# NAT2    chr8:  18386245-18403214  → 18383245-18406214
# CYP2B6  chr19: 40986299-41020397  → 40983299-41023397
# SLCO1B1 chr12: 21126194-21241797  → 21123194-21244797
# CYP3A5  chr7:  99646194-99684999  → 99643194-99687999

declare -A GENE_MAP
GENE_MAP["CYP2C9"]="chr10:94930000-94995000"
GENE_MAP["CYP4F2"]="chr19:15873000-15906000"
GENE_MAP["NAT2"]="chr8:18383000-18406000"
GENE_MAP["CYP2B6"]="chr19:40983000-41023000"
GENE_MAP["SLCO1B1"]="chr12:21123000-21245000"
GENE_MAP["CYP3A5"]="chr7:99643000-99688000"

mkdir -p "$CRAI_CACHE" "$LOG_DIR"
for gene in "${!GENE_MAP[@]}"; do mkdir -p "$BASE_DIR/$gene"; done

export BASE_DIR REF_FA CRAI_CACHE SAM_THREADS LOG_DIR
for gene in "${!GENE_MAP[@]}"; do export "$gene"="${GENE_MAP[$gene]}"; done

# ==========================================
# Download Function
# ==========================================
download_slice() {
    local raw_line="$1"

    local clean_url="${raw_line##*/ftp/}"
    clean_url="${clean_url/ftp:\/\//https:\/\/}"

    local sample_id
    sample_id=$(echo "$clean_url" | grep -oE "(HG|NA)[0-9]+" | head -n 1)

    if [[ -z "$clean_url" || -z "$sample_id" ]]; then return; fi

    local log_file="$LOG_DIR/${sample_id}.log"
    export CRAM_REFERENCE="$REF_FA"

    cd "$CRAI_CACHE" || {
        echo "[ERROR] Cannot cd into CRAI_CACHE" | tee -a "$log_file"
        return 1
    }

    local genes=("CYP2C9" "CYP4F2" "NAT2" "CYP2B6" "SLCO1B1" "CYP3A5")

    for gene in "${genes[@]}"; do
        local coords="${!gene}"
        local out_bam="$BASE_DIR/$gene/${sample_id}_${gene}.bam"
        local out_bai="${out_bam}.bai"

        # Safe resume — skip if BAM exists, non-empty, and indexed
        if [[ -s "$out_bam" && -f "$out_bai" ]]; then
            if samtools quickcheck "$out_bam" 2>/dev/null; then
                echo "[SKIP] $sample_id $gene" >> "$log_file"
                continue
            else
                rm -f "$out_bam" "$out_bai"
            fi
        else
            rm -f "$out_bam" "$out_bai"
        fi

        # Retry loop
        local attempt=0
        local success=false
        while (( attempt < 3 )); do
            (( attempt++ ))

            samtools view \
                -@ "$SAM_THREADS" \
                -T "$REF_FA" \
                -b -o "$out_bam" \
                "$clean_url" "$coords" \
                2>>"$log_file"

            if [[ -s "$out_bam" ]]; then
                samtools index -@ "$SAM_THREADS" "$out_bam" 2>>"$log_file"
                if samtools quickcheck "$out_bam" 2>>"$log_file"; then
                    echo "[OK] $sample_id $gene" >> "$log_file"
                    success=true
                    break
                else
                    rm -f "$out_bam" "$out_bai"
                fi
            else
                rm -f "$out_bam"
                sleep 30
            fi
        done

        if [[ "$success" == false ]]; then
            echo "[FAIL] $sample_id $gene — gave up after 3 attempts" \
                | tee -a "$LOG_DIR/failed_downloads.txt"
        fi
    done
}

export -f download_slice

# ==========================================
# Execution
# ==========================================
echo "🔥 Launching Re-Download with Correct Aldy Coordinates..."
echo "📂 Writing to: $BASE_DIR"
echo "🧵 Settings: $JOBS parallel patients | $SAM_THREADS threads each"
echo ""
echo "Gene coordinates (Aldy internal ± 3000bp):"
for gene in "${!GENE_MAP[@]}"; do
    echo "  $gene → ${GENE_MAP[$gene]}"
done
echo ""

cat "$URL_LIST" | parallel --jobs "$JOBS" --progress download_slice {}

echo ""
echo "✅ Re-download complete!"
total_fail=$(wc -l < "$LOG_DIR/failed_downloads.txt" 2>/dev/null || echo 0)
echo "   Failed: $total_fail → $LOG_DIR/failed_downloads.txt"