#!/usr/bin/env bash
set -euo pipefail

# Wrapper script to run DESeq2 analysis with your featureCounts data
# This creates the metadata file and runs the analysis

echo "=========================================="
echo "DESeq2 Analysis for Atopic Dermatitis"
echo "=========================================="
echo ""

# Step 1: Create metadata file
echo "Step 1: Creating metadata file..."
bash create_metadata.sh
echo ""

# Step 2: Run DESeq2 analysis
echo "Step 2: Running DESeq2 analysis..."
echo "  - Input: /data/TranscriptAbundance/featureCounts/feature_counts.txt"
echo "  - Metadata: /scratch/metadata.csv"
echo "  - Comparing: AL (Atopic Lesional) vs AN (Atopic Non-lesional)"
echo ""

bash runDESeq2.sh \
  "Count_matrix" \
  "../data/TranscriptAbundance/featureCounts/feature_counts.txt" \
  "" \
  "" \
  "" \
  "../scratch/metadata.csv" \
  "condition" \
  "5" \
  "0.05" \
  "10" \
  "DESeq2_AL_vs_AN"

echo ""
echo "=========================================="
echo "✓ Analysis complete!"
echo "Results saved to /results/"
echo "=========================================="
