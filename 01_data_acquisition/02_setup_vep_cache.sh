#!/bin/bash

# ==========================================
# Configuration & Paths
# ==========================================
# Use absolute paths for flawless Docker volume mounting in WSL
PROJECT_DIR="/mnt/d/pgx_proj"
CACHE_DIR="$PROJECT_DIR/Reference/VEP_Cache"
SPECIES_DIR="$CACHE_DIR/homo_sapiens"

echo "🧬 Starting Ensembl-VEP Cache Setup via Docker..."

# ==========================================
# Pre-Flight Checks
# ==========================================
# 1. Verify Docker is running before doing anything
if ! docker info > /dev/null 2>&1; then
  echo "❌ Error: Docker is not running."
  echo "👉 Please open Docker Desktop in Windows and try again."
  exit 1
fi

# 2. Ensure the destination directory exists
mkdir -p "$CACHE_DIR"

# ==========================================
# Cache Check & Download Execution
# ==========================================
# Check if the 'homo_sapiens' folder is already sitting in your D: drive
if [ -d "$SPECIES_DIR" ]; then
    echo "✅ SUCCESS: VEP Cache already exists at $SPECIES_DIR"
    echo "⏭️  Skipping the massive 20GB download."
else
    echo "📥 Cache not found. Initiating Docker download and indexing sequence..."
    echo "⚠️  WARNING: This will download ~20GB of data and convert it. This may take a while!"
    
    # Ensure you have the absolute newest VEP 115 image
    docker pull ensemblorg/ensembl-vep:latest
    
    # Summon the container, mount your D: drive, and run the installer
    docker run --rm -t -i \
        -v "$CACHE_DIR":/opt/vep/.vep \
        ensemblorg/ensembl-vep:latest \
        INSTALL.pl -a c -s homo_sapiens -y GRCh38 -c /opt/vep/.vep --CONVERT
        
    echo "✅ VEP Cache successfully downloaded and indexed!"
fi

echo "🚀 You are fully armed and ready to run the 03_run_vep_docker.sh pipeline!"