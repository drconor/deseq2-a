#!/usr/bin/env Rscript
# Comparison test: Run both R script and RMD, compare outputs

suppressPackageStartupMessages({
  library(rmarkdown)
})

cat("==========================================\n")
cat("DESeq2 Analysis Comparison Test\n")
cat("==========================================\n\n")

# Set working directory
setwd("/code")

# Create metadata if needed
if (!file.exists("../scratch/metadata.csv")) {
  cat("Creating metadata file...\n")
  system("bash create_metadata.sh")
}

# Clean up old results
system("rm -rf ../results_rscript ../results_rmd", ignore.stdout=TRUE, ignore.stderr=TRUE)

# ============================================================================
# STEP 1: Run R Script Analysis
# ============================================================================
cat("STEP 1: Running R Script Analysis...\n")
cat("Output directory: ../results_rscript/\n\n")

result_r <- system("OUTPUT_DIR=../results_rscript Rscript deseq2_analysis.R Count_matrix /data/TranscriptAbundance/featureCounts/feature_counts.txt '' '' kallisto '' condition 5 0.05 6 DESeq2_results 2>&1", intern=FALSE)

if (result_r != 0) {
  cat("\n✗ R Script analysis FAILED!\n\n")
  quit(status=1)
}

cat("\n✓ R Script analysis complete\n\n")

# ============================================================================
# STEP 2: Run RMD Analysis  
# ============================================================================
cat("STEP 2: Running RMD Analysis...\n")
cat("Output directory: ../results_rmd/\n\n")

tryCatch({
  render('deseq2_analysis.Rmd', 
         output_dir='../results_rmd',
         output_file='deseq2_analysis.html',
         quiet=FALSE)
  cat("\n✓ RMD analysis complete\n\n")
}, error = function(e) {
  cat("\n✗ RMD analysis FAILED!\n")
  cat("Error:", conditionMessage(e), "\n\n")
  quit(status=1)
})

# ============================================================================
# STEP 3: Compare Outputs
# ============================================================================
cat("==========================================\n")
cat("COMPARING OUTPUTS\n")
cat("==========================================\n\n")

all_match <- TRUE

# Check CSV files
cat("1. Checking DESeq2_results.csv...\n")
csv_r <- "../results_rscript/DESeq2_results.csv"
csv_rmd <- "../results_rmd/DESeq2_results.csv"

if (file.exists(csv_r) && file.exists(csv_rmd)) {
  size_r <- file.info(csv_r)$size
  size_rmd <- file.info(csv_rmd)$size
  
  cat("   R script CSV size:", size_r, "bytes\n")
  cat("   RMD CSV size:", size_rmd, "bytes\n")
  
  data_r <- read.csv(csv_r, row.names=1)
  data_rmd <- read.csv(csv_rmd, row.names=1)
  
  cat("   R script rows:", nrow(data_r), "\n")
  cat("   RMD rows:", nrow(data_rmd), "\n")
  
  if (nrow(data_r) == nrow(data_rmd) && ncol(data_r) == ncol(data_rmd)) {
    cat("   ✓ Dimensions match!\n")
    
    if (all(rownames(data_r) == rownames(data_rmd))) {
      cat("   ✓ Gene order matches!\n")
      
      max_diff <- max(abs(data_r$padj - data_rmd$padj), na.rm=TRUE)
      cat("   Max difference in padj:", format(max_diff, scientific=TRUE), "\n")
      
      if (max_diff < 1e-10) {
        cat("   ✓ Values are identical!\n")
      } else {
        cat("   ⚠ Values differ!\n")
        all_match <- FALSE
      }
    } else {
      cat("   ✗ Gene order differs!\n")
      all_match <- FALSE
    }
  } else {
    cat("   ✗ Dimensions differ!\n")
    all_match <- FALSE
  }
} else {
  cat("   ✗ One or both CSV files missing!\n")
  cat("   R script exists:", file.exists(csv_r), "\n")
  cat("   RMD exists:", file.exists(csv_rmd), "\n")
  all_match <- FALSE
}

# Check images
cat("\n2. Checking images...\n")
for (img in c("MA_plot.png", "volcano_plot.png", "PCA.png")) {
  r_img <- file.path("../results_rscript", img)
  rmd_img <- file.path("../results_rmd", img)
  
  if (file.exists(r_img) && file.exists(rmd_img)) {
    cat("   ✓", img, "\n")
  } else {
    cat("   ✗", img, "missing\n")
    all_match <- FALSE
  }
}

# Check gene plots
cat("\n3. Checking gene plots...\n")
if (dir.exists("../results_rscript/plots_by_gene") && dir.exists("../results_rmd/plots_by_gene")) {
  r_plots <- list.files("../results_rscript/plots_by_gene", pattern="\\.png$")
  rmd_plots <- list.files("../results_rmd/plots_by_gene", pattern="\\.png$")
  
  cat("   R script:", length(r_plots), "plots\n")
  cat("   RMD:", length(rmd_plots), "plots\n")
  
  if (length(r_plots) == length(rmd_plots)) {
    cat("   ✓ Same count!\n")
  } else {
    cat("   ✗ Different counts!\n")
    all_match <- FALSE
  }
} else {
  cat("   ✗ Plot directories missing!\n")
  all_match <- FALSE
}

cat("\n==========================================\n")
if (all_match) {
  cat("✓ ALL OUTPUTS MATCH!\n")
} else {
  cat("✗ OUTPUTS DIFFER!\n")
}
cat("==========================================\n")

quit(status=ifelse(all_match, 0, 1))
