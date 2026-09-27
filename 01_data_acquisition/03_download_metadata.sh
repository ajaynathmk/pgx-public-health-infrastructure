#!/bin/bash

# ==========================================
# IGSR Metadata Auto-Downloader
# ==========================================
# Define where the file should be saved
OUTPUT_DIR="/mnt/d/pgx_proj/Metadata"
OUTPUT_FILE="${OUTPUT_DIR}/1000G_Master_Metadata.tsv"

# Ensure the directory exists
mkdir -p "$OUTPUT_DIR"

echo "🌐 Connecting to IGSR Data Portal API..."

# The exact cURL handshake captured from the browser
curl 'https://www.internationalgenome.org/api/beta/sample/_search/igsr_samples.tsv' \
  -H 'accept: text/html,application/xhtml+xml,application/xml;q=0.9,image/avif,image/webp,image/apng,*/*;q=0.8' \
  -H 'accept-language: en-US,en;q=0.8' \
  -H 'cache-control: max-age=0' \
  -H 'content-type: application/x-www-form-urlencoded' \
  -H 'origin: https://www.internationalgenome.org' \
  -H 'priority: u=0, i' \
  -H 'referer: https://www.internationalgenome.org/data-portal/sample' \
  -H 'sec-ch-ua: "Brave";v="147", "Not.A/Brand";v="8", "Chromium";v="147"' \
  -H 'sec-ch-ua-mobile: ?0' \
  -H 'sec-ch-ua-platform: "Windows"' \
  -H 'sec-fetch-dest: document' \
  -H 'sec-fetch-mode: navigate' \
  -H 'sec-fetch-site: same-origin' \
  -H 'sec-fetch-user: ?1' \
  -H 'sec-gpc: 1' \
  -H 'upgrade-insecure-requests: 1' \
  -H 'user-agent: Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/147.0.0.0 Safari/537.36' \
  --data-raw 'json=%7B%22fields%22%3A%5B%22name%22%2C%22sex%22%2C%22biosampleId%22%2C%22populations.code%22%2C%22populations.name%22%2C%22populations.superpopulationCode%22%2C%22populations.superpopulationName%22%2C%22populations.elasticId%22%2C%22dataCollections.title%22%5D%2C%22column_names%22%3A%5B%22Sample+name%22%2C%22Sex%22%2C%22Biosample+ID%22%2C%22Population+code%22%2C%22Population+name%22%2C%22Superpopulation+code%22%2C%22Superpopulation+name%22%2C%22Population+elastic+ID%22%2C%22Data+collections%22%5D%7D' \
  -o "$OUTPUT_FILE" --silent

# ==========================================
# Validation Check
# ==========================================
if [ -f "$OUTPUT_FILE" ]; then
    line_count=$(wc -l < "$OUTPUT_FILE")
    echo "✅ Success! Downloaded $line_count lines to $OUTPUT_FILE"
    echo "📊 Column Preview:"
    head -n 2 "$OUTPUT_FILE"
else
    echo "❌ Download failed."
fi