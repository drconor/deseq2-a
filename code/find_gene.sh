#!/usr/bin/env bash
set -euo pipefail

# Search for ENSG00000124762 in the GTF file
# We'll look for lines with this gene_id and extract the gene_name

echo "Searching for ENSG00000124762 in annotation file..."

# Find the annotation GTF file - try common locations
if [ -f "../data/annotation/gencode.v42.basic.annotation.gtf" ]; then
    GTF="../data/annotation/gencode.v42.basic.annotation.gtf"
elif [ -f "../data/gencode.v42.basic.annotation.gtf" ]; then
    GTF="../data/gencode.v42.basic.annotation.gtf"
else
    echo "ERROR: Could not find GTF annotation file" >&2
    exit 1
fi

echo "Found GTF file: $GTF"
echo ""

# Search for our gene and extract gene_name
grep "ENSG00000124762" "$GTF" | grep "gene_name" | head -1 | \
    sed -n 's/.*gene_name "\([^"]*\)".*/\1/p' > ../results/gene_name.txt

if [ -s ../results/gene_name.txt ]; then
    GENE_NAME=$(cat ../results/gene_name.txt)
    echo "Gene Name: $GENE_NAME"
    echo ""
    echo "Full gene entry:"
    grep "ENSG00000124762" "$GTF" | grep "^chr.*gene" | head -1
else
    echo "Gene not found in annotation file"
    exit 1
fi
