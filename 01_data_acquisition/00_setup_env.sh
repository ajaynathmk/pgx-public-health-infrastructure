#!/bin/bash

# Exit immediately if a command fails
set -e

ENV_NAME="pgx_proj"

echo "🧬 Starting Master Micromamba Setup for: $ENV_NAME"
echo "--------------------------------------------------------"

# 1. Create the empty environment
echo "🌱 Step 1: Creating the environment..."
micromamba create -n "$ENV_NAME" -y

# 2. Install ALL conda dependencies in ONE command
# We explicitly force the -n flag so it absolutely goes into pgx_proj
echo "📦 Step 2: Installing all Conda tools (including parallel and bcftools)..."
micromamba install -n "$ENV_NAME" -c conda-forge -c bioconda \
    python=3.11 pip pandas numpy samtools parallel plotly seaborn jupyter bcftools -y

# 3. Install Aldy via pip separately
echo "💊 Step 3: Installing Aldy via pip..."
micromamba run -n "$ENV_NAME" pip install aldy

# 4. Auto-accept the Parallel citation to keep logs clean
echo "🤫 Step 4: Configuring GNU Parallel..."
micromamba run -n "$ENV_NAME" mkdir -p ~/.parallel
micromamba run -n "$ENV_NAME" touch ~/.parallel/will-cite

echo ""
echo "✅ Environment '$ENV_NAME' setup is completely finished!"
echo "--------------------------------------------------------"
echo "👉 You MUST manually activate the environment now by typing:"
echo "   micromamba activate $ENV_NAME"
