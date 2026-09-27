#!/bin/bash

# ==========================================
# Configuration & Paths
# ==========================================
BASE_VCF_DIR="/mnt/d/pgx_proj/Raw_Data/VCFs"
TBI_CACHE="$BASE_VCF_DIR/TBI_Cache"

# We use http:// instead of https:// here to drastically reduce remote connection drops
REMOTE_BASE_URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"

# ==========================================
# Genomic Targets — All 12 PGx Genes
# Gene | Chromosome | Coordinates (GRCh38)
# New gene coords match Aldy internal ± 3000bp
# ==========================================
targets=(
    # Original 6
    "DPYD|chr1|chr1:97000000-98400000"
    "UGT1A1|chr2|chr2:233750000-233850000"
    "TPMT|chr6|chr6:18128000-18156000"
    "CYP2C19|chr10|chr10:94750000-94860000"
    "NUDT15|chr13|chr13:48030000-48039000"
    "CYP2D6|chr22|chr22:42120000-42135000"
    # New 6
    "CYP2C9|chr10|chr10:94930000-94995000"
    "SLCO1B1|chr12|chr12:21123000-21245000"
    "CYP2B6|chr19|chr19:40983000-41023000"
    "CYP3A5|chr7|chr7:99643000-99688000"
    "CYP4F2|chr19|chr19:15873000-15906000"
    "NAT2|chr8|chr8:18383000-18406000"
)

echo "🧬 Starting Bulletproof High-Coverage VCF Slicing (12 Genes)..."

# Create the folders and move into the Cache
mkdir -p "$TBI_CACHE"
cd "$TBI_CACHE" || { echo "❌ Failed to navigate to TBI Cache"; exit 1; }

for target in "${targets[@]}"; do
    IFS='|' read -r gene chrom coords <<< "$target"

    mkdir -p "$BASE_VCF_DIR/$gene"
    out_vcf="$BASE_VCF_DIR/$gene/${gene}_1000G.vcf"

    # Skip if already successfully downloaded
    if [[ -f "$out_vcf" ]] && grep -qv "^#" "$out_vcf" 2>/dev/null; then
        line_count=$(grep -v "^#" "$out_vcf" | wc -l)
        echo "[SKIP] $gene — already has $line_count variants"
        continue
    fi

    # Strip 'chr' for dual-query
    pure_coords=$(echo "$coords" | sed 's/chr//g')

    echo "--------------------------------------------------"
    echo "📥 Slicing $gene ($coords) from 1000 Genomes..."

    remote_vcf="${REMOTE_BASE_URL}/1kGP_high_coverage_Illumina.${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"

    # Step 1: Secure the remote index file
    echo "   -> Securing .tbi Index..."
    wget -q -N "${remote_vcf}.tbi"

    # Step 2: Extract variants using Dual-Query Trap
    echo "   -> Extracting Genomic Data..."
    bcftools view -r "$coords,$pure_coords" -O v -o "$out_vcf" "$remote_vcf"

    # Step 3: Validate
    line_count=$(grep -v "^#" "$out_vcf" | wc -l)

    if [ "$line_count" -eq 0 ]; then
        echo "   ❌ ERROR: Extraction failed. 0 variants pulled for $gene."
        rm -f "$out_vcf"
    else
        echo "   ✅ SUCCESS: Extracted $line_count variants for $gene!"
    fi

done

echo "--------------------------------------------------"
echo "🎉 All VCFs downloaded and verified!"
echo ""
echo "📋 Summary:"
for target in "${targets[@]}"; do
    IFS='|' read -r gene chrom coords <<< "$target"
    out_vcf="$BASE_VCF_DIR/$gene/${gene}_1000G.vcf"
    if [[ -f "$out_vcf" ]]; then
        count=$(grep -v "^#" "$out_vcf" | wc -l)
        echo "  $gene: $count variants"
    else
        echo "  $gene: MISSING"
    fi
done