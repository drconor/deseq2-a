#!/usr/bin/env bash
set -euo pipefail

# Wrapper to run the comparison test

echo "Starting comparison test..."
cd /code

# Clean up any previous results
rm -rf ../results_rscript ../results_rmd

# Run comparison
Rscript compare_outputs.R

echo ""
echo "Comparison test complete!"
echo "Check logs above for results."
