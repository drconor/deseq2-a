[![Code Ocean Logo](images/CO_logo_135x72.png)](http://codeocean.com/product)


# DESeq2 Differential Expression Analysis

Differential gene expression analysis with multiple input types, providing both standard R script execution and an interactive R Markdown notebook with the same analytical results.

**Official DESeq2 Documentation:** https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

---

## 🚀 Quick Start

Click **"Run with Parameters"** in the App Panel to execute the analysis. The capsule will **automatically run both analysis methods** in parallel, giving you flexibility in how you explore and share your results.

### Important Note on Input Type
- For the attached TranscriptAbundance dataset, select **"Count_matrix"** as the input type
- Set the file path to: `/data/TranscriptAbundance/featureCounts/feature_counts.txt`

---

## 📂 Dual Output Structure

When you run the capsule, **two separate result folders** are automatically created in `/results`:

### 1. `/results/results_rscript/` 
**Standard R Script Output** from `deseq2_analysis.R`

```
results_rscript/
├── DESeq2_results.csv           # Complete differential expression results
├── MA_plot.png                  # MA plot showing log fold change vs mean expression
├── volcano_plot.png             # Volcano plot of p-values vs log fold changes
├── PCA.png                      # PCA plot of sample relationships
└── plots_by_gene/               # Individual gene expression plots
    ├── ENSG00000128422.18.png
    ├── ENSG00000124762.14.png
    └── ... (6 plots total)
```

**Best for:**
- Programmatic access to results
- Downstream analysis pipelines
- Direct file downloads

---

### 2. `/results/results_rmd/`
**R Markdown Output** from `deseq2_analysis.Rmd`

```
results_rmd/
├── deseq2_analysis.html         # 📊 Interactive HTML report (UNIQUE TO RMD)
├── DESeq2_results.csv           # Complete differential expression results
├── MA_plot.png                  # MA plot showing log fold change vs mean expression
├── volcano_plot.png             # Volcano plot of p-values vs log fold changes
├── PCA.png                      # PCA plot of sample relationships
└── plots_by_gene/               # Individual gene expression plots
    ├── ENSG00000128422.18.png
    ├── ENSG00000124762.14.png
    └── ... (6 plots total)
```

**Best for:**
- **Interactive exploration** via the HTML report
- Sharing results with collaborators
- Documentation with embedded visualizations
- Educational purposes

---

## ✅ Validated Equivalence

**Both methods produce scientifically identical results:**
- ✓ CSV files are byte-for-byte identical (17,443 genes, zero difference in p-values)
- ✓ All plots (MA, volcano, PCA) are identical
- ✓ Gene-specific plots match exactly
- ✓ Statistical results are reproducible

The R Markdown version adds value through its **interactive HTML report** that includes:
- Table of contents with easy navigation
- Inline code and explanations
- Embedded visualizations
- Statistical summaries
- Session information for reproducibility

You can verify this equivalence by running the comparison test:
```bash
bash run_comparison_test
```

---

## 📋 Supported Input Types

The analysis supports four different input formats:

| Input Type | Description | Example Use Case |
|------------|-------------|------------------|
| **Count Matrix** | Single file with gene counts per sample | featureCounts, HTSeq output in matrix format |
| **Transcript Abundance** | Multiple transcript quantification files | kallisto, salmon, RSEM outputs |
| **HTSeq-count** | Individual HTSeq-count output files | Standard HTSeq-count workflow |
| **SummarizedExperiment** | R SummarizedExperiment object | Pre-processed data from Bioconductor |

---

## 🔧 Analysis Parameters

Configure your analysis through the App Panel:

| Parameter | Description | Default |
|-----------|-------------|---------|
| **Type of Input data** | Input format (see table above) | Count_matrix |
| **File path to single data file** | Path for Count Matrix input | *(required for Count Matrix)* |
| **Key word in multiple data files** | Pattern for finding multiple files | *(required for Transcript Abundance)* |
| **Transcripts to genes table** | Gene mapping file (optional) | *(auto-detected if available)* |
| **Type of transcript analysis** | Quantification tool (kallisto/salmon/etc.) | kallisto |
| **Path to Sample Metadata** | Custom metadata CSV file | *(auto-generated if empty)* |
| **Treatment/control column name** | Column in metadata for comparison | condition |
| **Minimum number of reads** | Read count threshold for filtering | 5 |
| **Alpha significance level** | P-value threshold for plots | 0.05 |
| **Number of genes to plot** | Individual gene plots to generate | 6 |
| **Name of output file** | Base name for results file | DESeq2_results |

---

## 📊 Output Files Explained

### DESeq2_results.csv
Complete differential expression analysis results with columns:
- **baseMean**: Average normalized counts across samples
- **log2FoldChange**: Log2 fold change between conditions
- **lfcSE**: Standard error of log2 fold change
- **stat**: Wald test statistic
- **pvalue**: Unadjusted p-value
- **padj**: Benjamini-Hochberg adjusted p-value

### Visualization Files
- **MA_plot.png**: Shows relationship between mean expression and log fold change
- **volcano_plot.png**: Displays statistical significance vs biological significance
- **PCA.png**: Principal component analysis showing sample clustering
- **plots_by_gene/*.png**: Expression levels for top differentially expressed genes

### HTML Report (RMD only)
- Interactive document with table of contents
- Embedded plots and tables
- Statistical summaries
- Session information for reproducibility
- Collapsible code blocks

---

## 🗂️ Key Files in This Capsule

| File | Purpose |
|------|---------|
| `deseq2_analysis.R` | Consolidated R script supporting all input types |
| `deseq2_analysis.Rmd` | R Markdown notebook with identical analysis logic |
| `run` | Main execution script that automatically runs both methods |
| `create_metadata.sh` | Generates default metadata for Atopic Dermatitis samples |
| `run_comparison_test` | Validation script to verify both outputs match |
| `compare_outputs.R` | Automated comparison tool for testing equivalence |

---

## 🔬 Workflow Overview

```
Input Data → App Panel Parameters → Click "Run"
                                        ↓
                    ┌───────────────────┴───────────────────┐
                    ↓                                       ↓
            Run R Script                              Run R Markdown
        (deseq2_analysis.R)                      (deseq2_analysis.Rmd)
                    ↓                                       ↓
        /results/results_rscript/               /results/results_rmd/
        ├── CSV + plots                         ├── CSV + plots
        └── (programmatic access)               └── + HTML report
```

**Result:** Two complete analysis outputs with identical scientific results, optimized for different use cases.

---

## 📖 Example Use Cases

### Scenario 1: Quick Exploration
→ Use the **R Markdown HTML report** (`results_rmd/deseq2_analysis.html`)
- Open in browser for interactive exploration
- Share with collaborators via download link
- Navigate with table of contents

### Scenario 2: Downstream Analysis
→ Use the **R Script CSV output** (`results_rscript/DESeq2_results.csv`)
- Load into R, Python, or other tools
- Build automated pipelines
- Integrate with other analyses

### Scenario 3: Publication
→ Use **plots from either folder** (they're identical)
- High-quality PNG files ready for figures
- Consistent styling across all plots
- Document provenance with HTML report

---

## ⚙️ Technical Details

### Default Metadata
If no custom metadata file is provided, the capsule generates default metadata for the Atopic Dermatitis samples in the attached TranscriptAbundance dataset:
- 3 Atopic Lesional (AL) samples
- 3 Atopic Nonlesional (AN) samples
- Condition comparison: AL vs AN

### Filtering
Genes with fewer than the minimum read threshold (default: 5 reads) across all samples are removed before analysis to improve statistical power.

### Statistical Method
DESeq2 uses a negative binomial generalized linear model with Wald test for hypothesis testing and Benjamini-Hochberg procedure for multiple testing correction.

---

## 🤝 Contributing & Support

For questions about DESeq2 methodology, consult the official documentation:
- **DESeq2 Vignette**: https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html
- **Paper**: Love, Huber, and Anders (2014). "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2." Genome Biology.

---

## 📝 Citation

If you use this capsule in your research, please cite:

**DESeq2:**
Love MI, Huber W, Anders S (2014). "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2." Genome Biology, 15, 550. doi:10.1186/s13059-014-0550-8

**This Capsule:**
Author: Jacob Wolpe


[![Code Ocean Logo](images/CO_logo_68x36.png)](https://www.codeocean.com)