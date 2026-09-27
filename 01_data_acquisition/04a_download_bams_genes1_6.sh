#!/bin/bash

# ==========================================
# Configuration & Paths
# ==========================================
BASE_DIR="/mnt/d/pgx_proj/Raw_Data/BAMs"
REF_FA="/mnt/d/pgx_proj/Reference/BAM_Reference_Genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
URL_LIST="/mnt/d/pgx_proj/Reference/urls.txt"
THREADS=2

# The quarantine folder for messy CRAI files
CRAI_CACHE="/mnt/d/pgx_proj/Reference/CRAI_Cache"

# ==========================================
# Genomic Targets (GRCh38)
# ==========================================
export DPYD="chr1:97000000-98400000"
export UGT1A1="chr2:233750000-233850000"
export TPMT="chr6:18128000-18156000"
export CYP2C19="chr10:94750000-94860000"
export NUDT15="chr13:48030000-48039000"
export CYP2D6="chr22:42120000-42135000"

# Create all folders automatically
mkdir -p "$BASE_DIR/DPYD" "$BASE_DIR/UGT1A1" "$BASE_DIR/TPMT" \
         "$BASE_DIR/CYP2C19" "$BASE_DIR/NUDT15" "$BASE_DIR/CYP2D6"
mkdir -p "$CRAI_CACHE"

export BASE_DIR
export REF_FA
export CRAI_CACHE

# ==========================================
# The Core Download & Slicing Function
# ==========================================
download_slice() {
    local raw_line="$1"
    
    # 1. Isolate the URL and Patient ID cleanly
    local url=$(echo "$raw_line" | grep -oE "(http|https|ftp)://[^ ]+")
    local sample_id=$(echo "$url" | grep -m 1 -oE "(HG|NA)[0-9]+")
    
    # Tell samtools where the reference is
    export CRAM_REFERENCE="$REF_FA"

    # 2. Define our Array of Genes and Coordinates
    local targets=(
        "DPYD|$DPYD"
        "UGT1A1|$UGT1A1"
        "TPMT|$TPMT"
        "CYP2C19|$CYP2C19"
        "NUDT15|$NUDT15"
        "CYP2D6|$CYP2D6"
    )

    # 🛑 THE FIX: Move into the quarantine folder before downloading!
    # Because our output variables use absolute paths, the BAMs will still
    # go to the correct gene folders, but the .crai trash stays here.
    cd "$CRAI_CACHE" || exit

    # 3. Loop through each gene, check if it exists, and download if missing
    for target in "${targets[@]}"; do
        # Split the string by the "|" character
        local gene="${target%%|*}"
        local coords="${target##*|}"
        
        local out_bam="$BASE_DIR/$gene/${sample_id}_${gene}.bam"

        # Safe Resume: Only download if the BAM or its Index (.bai) is missing
        if [ ! -f "$out_bam" ] || [ ! -f "${out_bam}.bai" ]; then
            samtools view -T "$REF_FA" -b -o "$out_bam" "$url" "$coords"
            samtools index "$out_bam"
        fi
    done
}

export -f download_slice

# ==========================================
# Execution
# ==========================================
echo "🚀 Launching the Master 6-Gene CRAM Slicer..."
echo "📂 Base Directory: $BASE_DIR"
echo "🗑️  Sending messy .crai files to: $CRAI_CACHE"

# Run in parallel across all 2,504 patients
cat "$URL_LIST" | parallel --jobs $THREADS --progress download_slice {}

echo "✅ Pipeline Complete! All 6 genes are safely stored, and the root directory is clean."
