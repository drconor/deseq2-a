#!/usr/bin/env bash
set -euo pipefail

# Create metadata file for DESeq2 analysis
# This script creates the sample grouping file in /scratch/metadata.csv

echo "Creating metadata file for Atopic Dermatitis samples..."

mkdir -p ../scratch

cat > ../scratch/metadata.csv << 'EOF'
Run,condition,group_name
SRR12553604,AL,Atopic_Lesional
SRR12553603,AL,Atopic_Lesional
SRR12553600,AL,Atopic_Lesional
SRR12553602,AN,Atopic_Nonlesional
SRR12553601,AN,Atopic_Nonlesional
SRR12553598,AN,Atopic_Nonlesional
EOF

echo "✓ Metadata file created at /scratch/metadata.csv"
echo ""
echo "File contents:"
cat ../scratch/metadata.csv
echo ""
echo "Ready to run DESeq2 analysis!"
