#!/usr/bin/env bash
set -euo pipefail

# Wrapper script to run DESeq2 analysis with your featureCounts data
# This creates the metadata file and runs the analysis

echo "=========================================="
echo "DESeq2 Analysis for Atopic Dermatitis"
echo "=========================================="
echo ""

# Run DESeq2 analysis with hardcoded metadata
echo "Running DESeq2 analysis..."
echo "  - Input: /data/TranscriptAbundance/featureCounts/feature_counts.txt"
echo "  - Metadata: Hardcoded in count_matrix.R"
echo "  - Comparing: AL (Atopic Lesional) vs AN (Atopic Non-lesional)"
echo "  - Samples AL: SRR12553604, SRR12553603, SRR12553600"
echo "  - Samples AN: SRR12553602, SRR12553601, SRR12553598"
echo ""

bash runDESeq2.sh \
  "Count_matrix" \
  "../data/TranscriptAbundance/featureCounts/feature_counts.txt" \
  "" \
  "" \
  "" \
  "" \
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
