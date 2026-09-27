#!/bin/bash

# ==========================================
# Configuration & Paths
# ==========================================
# We define the root path so you can run this script from anywhere
REF_DIR="/mnt/d/pgx_proj/Reference/BAM_Reference_Genome"

echo "🧬 Starting Reference Genome & Metadata Acquisition..."

# 1. Ensure the target directory exists and move into it
mkdir -p "$REF_DIR"
cd "$REF_DIR" || { echo "❌ Failed to navigate to $REF_DIR"; exit 1; }

# ==========================================
# Phase 1: Reference Genome Downloading
# ==========================================
# The '-nc' (no-clobber) flag tells wget to skip the download if the file already exists,
# preventing you from accidentally re-downloading 3.2GB if you run the script twice.

echo "📥 Downloading GRCh38 Reference Genome (3.2 GB)..."
wget -nc --no-check-certificate https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa

echo "📥 Downloading GRCh38 Index file (.fai)..."
wget -nc --no-check-certificate https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa.fai

# ==========================================
# Phase 2: URL Indexing & Formatting
# ==========================================
# We use HTTPS to bypass standard institutional firewalls

echo "🌐 Downloading the 1000 Genomes Master Index..."
wget -O 1000G_2504_high_coverage.sequence.index --no-check-certificate https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index

echo "✂️  Parsing Index to extract high-coverage CRAM URLs..."
# We use the relaxed grep search to avoid hidden whitespace errors
grep '\.cram' 1000G_2504_high_coverage.sequence.index | awk '{print "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/" $1}' > urls.txt

# Clean up the raw index file to keep the directory pristine
rm 1000G_2504_high_coverage.sequence.index

# ==========================================
# Verification
# ==========================================
echo ""
echo "✅ Setup Complete! Verifying urls.txt:"
echo "------------------------------------------------"
head -n 3 urls.txt
echo "..."
echo "------------------------------------------------"

# Count the lines to verify the payload
TOTAL_URLS=$(wc -l < urls.txt)
echo "📊 Total Patient CRAM links extracted: $TOTAL_URLS"

if [ "$TOTAL_URLS" -ge 2504 ]; then
    echo "🟢 SUCCESS: You are ready to run 01_download_bams.sh!"
else
    echo "🔴 WARNING: Extracted URLs seem suspiciously low. Check network connection."
fi
