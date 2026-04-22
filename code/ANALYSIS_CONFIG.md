# DESeq2 Analysis Configuration

## Data Asset
- **Mount Point**: TranscriptAbundance
- **Input File**: `star_salmon/salmon.merged.gene_counts.tsv`
- **Type**: Gene count matrix from Salmon

## Sample Information
The analysis uses 6 samples:
- **Atopic Nonlesional (AN)**: SRR12553598, SRR12553601, SRR12553602
- **Atopic Lesional (AL)**: SRR12553600, SRR12553603, SRR12553604

## Metadata
The metadata file `metadata_template.csv` contains:
- Sample IDs matching the column names in the count matrix
- Condition labels (AN vs AL)
- Group names for comparison

## Analysis Parameters
The run script is configured with:
- **Input Type**: Count_matrix (pre-computed gene counts)
- **Counts File**: `../data/TranscriptAbundance/star_salmon/salmon.merged.gene_counts.tsv`
- **Metadata**: `../scratch/metadata.csv`
- **Condition Column**: "condition" (compares AN vs AL)
- **Min Reads Filter**: 5 (genes with fewer than 5 reads are filtered)
- **Alpha (p-value)**: 0.05
- **Number of Plots**: 6 (top 6 differentially expressed genes plotted)

## Running the Analysis
Simply click **Reproducible Run** to execute the analysis with the configured parameters.

The analysis will:
1. Load the gene count matrix
2. Apply metadata to assign samples to conditions
3. Run DESeq2 differential expression analysis
4. Generate results in both R script and R Markdown formats

## Results
Results will be saved to:
- `/results/results_rscript/` - R script output
- `/results/results_rmd/` - R Markdown HTML report

## Key Outputs
- Differential expression statistics for all genes
- Volcano plots
- MA plots
- PCA plots
- Heatmaps
- Individual gene count plots for top hits
