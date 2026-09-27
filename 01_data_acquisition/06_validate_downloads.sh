#!/bin/bash
REPORT="validation_report.txt"
echo "Starting validation..." > $REPORT

find /mnt/d/pgx_proj/Raw_Data/BAMs -name "*.bam" | while read -r bam; do
    # 1. Check if file is valid BAM
    if ! samtools quickcheck "$bam"; then
        echo "[CORRUPT] $bam" >> $REPORT
        continue
    fi

    # 2. Check if file actually has reads
    READ_COUNT=$(samtools view -c "$bam")
    if [ "$READ_COUNT" -lt 10 ]; then
        echo "[EMPTY/LOW] $bam (Reads: $READ_COUNT)" >> $REPORT
    fi
done

echo "Validation complete. Check $REPORT for issues."