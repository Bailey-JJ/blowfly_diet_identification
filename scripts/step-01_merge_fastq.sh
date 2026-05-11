#!/bin/bash
# merge_fastq.sh
# Concatenates all .fastq.gz chunks for each pool into a single .fastq file
# ready for input into ONTbarcoder.
#
# Usage:
#   bash scripts/merge_fastq.sh
#
# Run from the root project directory
# Output files will be written to data/fasta/.

set -euo pipefail

RAW_DIR="data/raw"
OUT_DIR="data/fasta"

mkdir -p "$OUT_DIR"

for POOL in 7473_001 7473_002; do
    INPUT_DIR="$RAW_DIR/$POOL"
    OUTPUT_FILE="$OUT_DIR/${POOL}.fastq"

    if [ ! -d "$INPUT_DIR" ]; then
        echo "ERROR: Directory $INPUT_DIR not found. Check your RAW_DIR path."
        exit 1
    fi

    echo "Merging $POOL ..."
    cat "$INPUT_DIR"/*.fastq.gz | gunzip > "$OUTPUT_FILE"

    # Count reads as a quick sanity check
    READ_COUNT=$(awk 'NR % 4 == 1' "$OUTPUT_FILE" | wc -l)
    echo "  Done: $OUTPUT_FILE ($READ_COUNT reads)"
done

echo ""
echo "All pools merged. Files ready for ONTbarcoder in $OUT_DIR/"
