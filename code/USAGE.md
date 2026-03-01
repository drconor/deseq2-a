# Quick Start Guide for Your Atopic Dermatitis Analysis

## Overview
This capsule is configured to analyze your featureCounts data comparing:
- **AL** (Atopic Lesional): SRR12553604, SRR12553603, SRR12553600
- **AN** (Atopic Non-lesional): SRR12553602, SRR12553601, SRR12553598

## How to Run

### Option 1: Simple Run (Recommended)
Just click **"Reproducible Run"** - everything is pre-configured!

The analysis will:
1. Automatically create the metadata file with your sample groupings
2. Run DESeq2 on `/data/TranscriptAbundance/featureCounts/feature_counts.txt`
3. Compare AL vs AN conditions
4. Generate results in `/results/`

### Option 2: Customize Metadata File
If you want to use a different sample grouping:

1. Create `/scratch/metadata.csv` before running with this format:

```csv
Run,condition,group_name
SRR12553604,AL,Atopic_Lesional
SRR12553603,AL,Atopic_Lesional
SRR12553600,AL,Atopic_Lesional
SRR12553602,AN,Atopic_Nonlesional
SRR12553601,AN,Atopic_Nonlesional
SRR12553598,AN,Atopic_Nonlesional
```

**Important**: 
- `Run` column must match the sample column names in your feature_counts.txt file
- `condition` column specifies which group each sample belongs to
- You can add additional columns for batch effects or covariates

2. Run the analysis - it will automatically detect and use your metadata file

## Metadata File Format Details

The metadata CSV must have:
- **Header row**: Column names (first column must be "Run")
- **Run column**: Sample IDs that exactly match your count matrix column names
- **Condition column**: Treatment/group labels for differential expression
- **Optional columns**: Additional factors like patient ID, batch, timepoint, etc.

### Example with batch effects:
```csv
Run,condition,patient,batch
SRR12553604,AL,patient1,batch1
SRR12553603,AL,patient2,batch1
SRR12553600,AL,patient3,batch2
SRR12553602,AN,patient1,batch1
SRR12553601,AN,patient2,batch1
SRR12553598,AN,patient3,batch2
```

## Output Files

Results will be saved to `/results/` including:
- CSV file with differential expression results
- MA plot
- PCA plot
- Volcano plot  
- Individual gene plots (top 10 genes)

## Parameters Explained

The analysis uses these settings:
- **Input type**: Count_matrix (featureCounts output)
- **Counts file**: feature_counts.txt from your data asset
- **Metadata**: Auto-created in /scratch/metadata.csv
- **Condition**: "condition" column in metadata
- **Min reads filter**: 5 (genes with <5 total reads are filtered out)
- **Alpha**: 0.05 (significance threshold)
- **Genes to plot**: 10 (number of top genes to create individual plots for)
- **Output name**: DESeq2_AL_vs_AN

## Troubleshooting

**Sample names don't match?**
- Check that the Run column in metadata.csv exactly matches column names in feature_counts.txt
- Use only the SRR IDs, not full column names like "SRR12553604.bam"

**Want to change the condition column?**
- Edit run_analysis.sh and change "condition" to your column name

**Need a different design formula (e.g., with batch effects)?**
- For advanced designs, modify count_matrix.R line with the design formula
