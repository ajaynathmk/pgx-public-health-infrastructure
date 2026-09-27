#!/bin/bash

PROJECT_DIR="/mnt/d/pgx_proj"
VCF_BASE_DIR="${PROJECT_DIR}/Raw_Data/VCFs"
VEP_CACHE_DIR="${PROJECT_DIR}/Reference/VEP_Cache"
VEP_OUT_BASE="${PROJECT_DIR}/Results/VEP"
REF_DIR="${PROJECT_DIR}/Reference/BAM_Reference_Genome"

GENES=("DPYD" "UGT1A1" "TPMT" "CYP2C19" "NUDT15" "CYP2D6" "CYP2C9" "SLCO1B1" "CYP2B6" "CYP3A5" "CYP4F2" "NAT2")

echo "🧬 Starting Multi-Gene VEP Annotation Pipeline (12 Genes)..."
mkdir -p "$VEP_OUT_BASE"

echo "🧹 Phase 1: Standardizing VCF line endings..."
find "$VCF_BASE_DIR" -name "*.vcf" -type f -exec sed -i 's/\r$//' {} +

echo "🧬 Phase 2: Converting chr notation to Ensembl format..."
find "$VCF_BASE_DIR" -name "*.vcf" -type f -exec sed -i 's/^chr//g' {} +
find "$VCF_BASE_DIR" -name "*.vcf" -type f -exec sed -i 's/ID=chr/ID=/g' {} +
echo "✅ VCF files sanitized!"

for GENE in "${GENES[@]}"; do
    echo "========================================"
    echo "🚀 Processing $GENE..."

    mkdir -p "${VEP_OUT_BASE}/${GENE}"
    INPUT_VCF="${VCF_BASE_DIR}/${GENE}/${GENE}_1000G.vcf"
    OUTPUT_TSV="${VEP_OUT_BASE}/${GENE}/${GENE}_Full_Annotation.tsv"

    if [ ! -f "$INPUT_VCF" ]; then
        echo "⚠️  File not found: $INPUT_VCF. Skipping..."
        continue
    fi

    if [[ -f "$OUTPUT_TSV" && -s "$OUTPUT_TSV" ]]; then
        echo "[SKIP] $GENE — already annotated"
        continue
    fi

    docker run --rm \
        -v "${VEP_CACHE_DIR}:/opt/vep/.vep" \
        -v "${VCF_BASE_DIR}:/analysis" \
        -v "${REF_DIR}:/reference" \
        -v "${VEP_OUT_BASE}:/output" \
        ensemblorg/ensembl-vep:latest vep \
        -i "/analysis/${GENE}/${GENE}_1000G.vcf" \
        -o "/output/${GENE}/${GENE}_Full_Annotation.tsv" \
        --format vcf \
        --fasta "/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa" \
        --species homo_sapiens \
        --assembly GRCh38 \
        --offline \
        --cache \
        --tab \
        --force_overwrite \
        --everything \
        --pick

    if [[ -s "$OUTPUT_TSV" ]]; then
        count=$(grep -v "^#" "$OUTPUT_TSV" | wc -l)
        echo "✅ Finished $GENE — $count annotated variants"
    else
        echo "❌ FAILED $GENE — output is empty"
    fi
done

echo "========================================"
echo "📋 Final Summary:"
for GENE in "${GENES[@]}"; do
    OUTPUT_TSV="${VEP_OUT_BASE}/${GENE}/${GENE}_Full_Annotation.tsv"
    if [[ -f "$OUTPUT_TSV" && -s "$OUTPUT_TSV" ]]; then
        count=$(grep -v "^#" "$OUTPUT_TSV" | wc -l)
        echo "  $GENE: $count variants ✅"
    else
        echo "  $GENE: MISSING ❌"
    fi
done
echo "🏁 All tasks complete! Results in $VEP_OUT_BASE"
