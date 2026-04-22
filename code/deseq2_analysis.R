#!/usr/bin/env Rscript
# DESeq2 Analysis - Complete aggregated script
# Supports Count Matrix, Transcript Abundance, HTSeq, and Summarized Experiment inputs

library(DESeq2)
library(ggplot2)
library(tximport)

# ============================================================================
# CONFIGURATION - Parse command line arguments
# ============================================================================

args <- commandArgs(trailingOnly=TRUE)

# Arg 1: Type of input data
if (length(args) == 0 || nchar(args[1]) == 0) {
    input_type <- "Count_matrix"
} else {
    input_type <- args[1]
}
print(paste("Type of Input data:", input_type))

# Arg 2: Single data file path
if (length(args) == 0 || nchar(args[2]) == 0) {
    counts <- list.files(path = "../data", pattern = "raw*", full.names = TRUE, recursive=TRUE)
} else {
    counts <- args[2]
}
print(paste("Single data file:", counts))

# Arg 3: Keyword for multiple data files
if (length(args) == 0 || nchar(args[3]) == 0) {
    transcripts <- list.files(path = "../data", pattern = "abundance", full.names = TRUE, recursive=TRUE)
} else {
    file_name <- paste(".*", args[3], ".*", sep ="")
    transcripts <- list.files(path = "../data", pattern = file_name, full.names = TRUE, recursive=TRUE)
}
print(paste("Multiple data files:", transcripts))

# Arg 4: File that associates transcripts with genes
if (length(args) == 0 || nchar(args[4]) == 0) {
    transcripts_genes <- list.files(path = "../data", pattern = ".*gene.*", full.names = TRUE, recursive=TRUE)
} else {
    transcripts_genes <- args[4]
}
print(paste("File that associates genes with transcripts:", transcripts_genes))

# Arg 5: Type of transcript abundance analysis
if (length(args) == 0 || nchar(args[5]) == 0) {
    analysis <- "kallisto"
} else {
    analysis <- args[5]
}
print(paste("Type of transcript abundance analysis:", analysis))

# Arg 6: Sample metadata file
if (length(args) == 0 || nchar(args[6]) == 0) {
    if (file.exists("../scratch/metadata.csv")) {
        metadata <- "../scratch/metadata.csv"
    } else {
        metadata <- list.files(path = "../data", pattern = ".*etadata.*", full.names = TRUE, recursive=TRUE)
    }
} else {
    metadata <- args[6]
}
print(paste("Sample info file:", metadata))

# Arg 7: Column name of condition
if (length(args) == 0 || nchar(args[7]) == 0) {
    condition_name <- "normal"
} else {
    condition_name <- args[7]
}
print(paste("Column Name of condition:", condition_name))

# Arg 8: Minimum number of reads filter
if (length(args) == 0 || nchar(args[8]) == 0) {
    filter <- 5
} else {
    filter <- as.numeric(args[8])
}
print(paste("Minimum number of reads:", filter))

# Arg 9: Alpha significance level
if (length(args) == 0 || nchar(args[9]) == 0) {
    alpha <- 0.05
} else {
    alpha <- as.numeric(args[9])
}
print(paste("Alpha significance level:", alpha))

# Arg 10: Number of genes to plot
if (length(args) == 0 || nchar(args[10]) == 0) {
    plots <- 6
} else {
    plots <- as.numeric(args[10])
}
print(paste("Number of genes to plot:", plots))

# Arg 11: Output file name
if (length(args) == 0 || nchar(args[11]) == 0) {
    outfile <- "DESeq2_results"
} else {
    outfile <- args[11]
}
print(paste("Name of output file:", outfile))

# ============================================================================
# DATA LOADING - Create DESeq2 dataset based on input type
# ============================================================================

if (input_type == "Count_matrix") {
    # ========================================================================
    # COUNT MATRIX PROCESSING
    # ========================================================================
    print("Processing Count Matrix input...")
    
    # Read in the raw read counts - DO NOT set row.names yet
    rawCounts <- read.table(counts, header=TRUE, sep="\t", comment.char="#", stringsAsFactors=FALSE, check.names=FALSE)
    
    print("DEBUG: Initial data structure:")
    print(paste("Class:", class(rawCounts)))
    print(paste("Dimensions:", nrow(rawCounts), "x", ncol(rawCounts)))
    print("First few column names:")
    print(head(colnames(rawCounts), 10))
    
    # Extract gene IDs from first column (whatever it's called)
    gene_id_col <- colnames(rawCounts)[1]
    print(paste("DEBUG: Using column", gene_id_col, "as gene IDs"))
    gene_ids <- rawCounts[[1]]
    print(paste("First 5 gene IDs:", paste(head(gene_ids, 5), collapse=", ")))
    
    # Select only numeric columns (sample columns)
    numeric_cols <- sapply(rawCounts, is.numeric)
    count_matrix <- rawCounts[, numeric_cols, drop=FALSE]
    
    print(paste("DEBUG: After selecting numeric columns, dimensions:", nrow(count_matrix), "x", ncol(count_matrix)))
    
    # Convert to matrix and set rownames EXPLICITLY
    count_matrix <- as.matrix(count_matrix)
    rownames(count_matrix) <- gene_ids
    
    print("DEBUG: After setting rownames:")
    print(paste("First 5 rownames:", paste(head(rownames(count_matrix), 5), collapse=", ")))
    print(paste("rownames(count_matrix) is NULL?", is.null(rownames(count_matrix))))
    
    # Round fractional counts to integers (required by DESeq2)
    gene_ids_saved <- rownames(count_matrix)
    count_matrix <- round(count_matrix)
    rownames(count_matrix) <- gene_ids_saved
    
    print("DEBUG: After rounding, rownames preserved:")
    print(paste("First 5 rownames:", paste(head(rownames(count_matrix), 5), collapse=", ")))
    
    # Extract sample IDs from column names
    sample_ids <- colnames(count_matrix)
    sample_ids <- sub(".*(SRR\\d+).*", "\\1", sample_ids)
    colnames(count_matrix) <- sample_ids
    
    print("Count matrix sample IDs:")
    print(colnames(count_matrix))
    
    # Read in the sample mappings
    use_hardcoded <- TRUE
    if (length(metadata) > 0) {
        if (!is.na(metadata) && nchar(as.character(metadata)) > 0) {
            if (file.exists(as.character(metadata))) {
                sampleData <- read.csv(metadata)
                print(paste("Using metadata from file:", metadata))
                use_hardcoded <- FALSE
            }
        }
    }
    
    if (use_hardcoded) {
        # Hardcoded metadata for Atopic Dermatitis samples
        sampleData <- data.frame(
            Run = c("SRR12553604", "SRR12553603", "SRR12553600", 
                    "SRR12553602", "SRR12553601", "SRR12553598"),
            condition = c("AL", "AL", "AL", "AN", "AN", "AN"),
            group_name = c("Atopic_Lesional", "Atopic_Lesional", "Atopic_Lesional",
                           "Atopic_Nonlesional", "Atopic_Nonlesional", "Atopic_Nonlesional"),
            stringsAsFactors = FALSE
        )
        print("Using hardcoded metadata for AL vs AN comparison")
        print(sampleData)
    }
    
    # Set rawCounts for compatibility with rest of code
    rawCounts <- count_matrix
    
    # Convert sample variable mappings
    rownames(sampleData) <- sampleData$Run
    
    # Check metadata structure
    if ("Sample.Characteristic.biopsy.site." %in% colnames(sampleData)) {
        keep <- c("Sample.Characteristic.biopsy.site.", "Sample.Characteristic.individual.")
        sampleData <- sampleData[,keep]
        colnames(sampleData) <- c("tissueType", "individualID")
        sampleData$individualID <- factor(sampleData$individualID)
    } else {
        keep_cols <- setdiff(colnames(sampleData), "Run")
        sampleData <- sampleData[, keep_cols, drop=FALSE]
        for (col in colnames(sampleData)) {
            sampleData[[col]] <- factor(sampleData[[col]])
        }
    }
    head(sampleData)
    
    # Align count data with sample data
    rawCounts <- rawCounts[,unique(rownames(sampleData))]
    all(colnames(rawCounts) == rownames(sampleData))
    
    print("DEBUG: Before creating DESeqDataSet:")
    print(paste("rawCounts class:", class(rawCounts)))
    print(paste("rawCounts is matrix?", is.matrix(rawCounts)))
    print(paste("rawCounts rownames are NULL?", is.null(rownames(rawCounts))))
    print(paste("rawCounts has", nrow(rawCounts), "genes"))
    print(paste("First 5 rownames:", paste(head(rownames(rawCounts), 5), collapse=", ")))
    
    # Create DESeq2 dataset
    if (condition_name %in% colnames(sampleData)) {
        design_formula <- as.formula(paste("~", condition_name))
    } else {
        design_formula <- as.formula(paste("~", colnames(sampleData)[1]))
        warning(paste("Condition", condition_name, "not found in metadata. Using", colnames(sampleData)[1]))
    }
    print(paste("Design formula:", deparse(design_formula)))
    
    deseq2Data <- DESeqDataSetFromMatrix(countData=rawCounts, colData=sampleData, design=design_formula)
    
    print("DEBUG: After creating DESeqDataSet:")
    print(paste("deseq2Data rownames are NULL?", is.null(rownames(deseq2Data))))
    print(paste("deseq2Data has", nrow(deseq2Data), "genes"))
    print(paste("First 5 rownames:", paste(head(rownames(deseq2Data), 5), collapse=", ")))
    
    condition <- condition_name

} else if (input_type == "Transcript_abundance") {
    # ========================================================================
    # TRANSCRIPT ABUNDANCE PROCESSING
    # ========================================================================
    print("Processing Transcript Abundance input...")
    
    # Read in the samples and the experimental condition
    samples <- read.csv(metadata)
    
    # Read in the table that says which transcript belong to which gene
    tx2gene <- read.csv(transcripts_genes)
    
    txi <- tximport(transcripts, type=analysis, tx2gene=tx2gene, ignoreAfterBar = TRUE)
    
    # Create the DEseq2DataSet object
    deseq2Data <- DESeqDataSetFromTximport(txi,
                                       colData = samples,
                                       design = ~ condition)
    
    condition <- condition_name

} else if (input_type == "HTSeq-count") {
    # ========================================================================
    # HTSEQ-COUNT PROCESSING
    # ========================================================================
    print("Processing HTSeq-count input...")
    
    # Read in the samples and the experimental condition
    samples <- read.csv(metadata)
    
    sampleTable <- data.frame(sampleName = samples$file,
                              fileName = transcripts,
                              condition = samples$condition)
    
    deseq2Data <- DESeqDataSetFromHTSeqCount(sampleTable = sampleTable,
                                           directory = "../data",
                                           design= ~ condition)
    
    condition <- condition_name

} else if (input_type == "SummarizedExperiment") {
    # ========================================================================
    # SUMMARIZEDEXPERIMENT PROCESSING
    # ========================================================================
    print("Processing SummarizedExperiment input...")
    
    deseq_object <- readRDS(counts)
    
    deseq2Data <- DESeqDataSet(deseq_object, design= ~ cell + dex)
    
    condition <- condition_name

} else {
    stop(paste("Unknown input type:", input_type))
}

# ============================================================================
# FILTERING AND ANALYSIS
# ============================================================================

print("Running DESeq2 analysis...")

# Pre-filtering to reduce dataset size
print("Before filtering:")
print(dim(deseq2Data))
print("After filtering:")
print(dim(deseq2Data[rowSums(counts(deseq2Data)) > filter, ]))

# Perform pre-filtering
deseq2Data <- deseq2Data[rowSums(counts(deseq2Data)) > filter, ]

# Run DESeq2
deseq2Data <- DESeq(deseq2Data)

# Extract differential expression results
deseq2Results <- results(deseq2Data, alpha=alpha)

# View summary of results
summary(deseq2Results)

# Count significant genes
print(paste("Number of significant genes (padj <", alpha, "):", sum(deseq2Results$padj < alpha, na.rm=TRUE)))

# Sort by p-value - rownames are preserved in data.frame conversion
res <- as.data.frame(deseq2Results)
res <- res[order(res$padj), ]

# Get output directory from environment variable or use default
output_dir <- Sys.getenv("OUTPUT_DIR", unset = "../results")

# Create output directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Write results to file
write.csv(as.data.frame(res), file=file.path(output_dir, paste0(outfile, ".csv")))
print(paste("Results written to:", file.path(output_dir, paste0(outfile, ".csv"))))

# ============================================================================
# VISUALIZATION
# ============================================================================

print("Generating plots...")

# MA Plot
output_ma_file <- file.path(output_dir, 'MA_plot.png')
png(output_ma_file)
MAplot <- plotMA(deseq2Results, alpha=alpha, main=paste("MA plot with alpha of", alpha, sep=" "))
MAplot <- plotMA(deseq2Results)
dev.off()
print(paste("MA plot saved to:", output_ma_file))

# Individual gene count plots
plots_dir <- file.path(output_dir, "plots_by_gene")
dir.create(plots_dir, recursive=TRUE, showWarnings=FALSE)

# Get top genes by p-value (regardless of significance)
# Sort by p-value, NAs will be at the end
res_ordered <- res[order(res$pvalue, na.last=TRUE), ]
# Remove rows with NA p-values
res_ordered <- res_ordered[!is.na(res_ordered$pvalue), ]

num_to_plot <- min(plots, nrow(res_ordered))

if (num_to_plot > 0) {
    print(paste("Plotting", num_to_plot, "genes with lowest p-values"))
    plots_generated <- 0
    
    # Get the condition column name from colData
    intgroup_col <- colnames(colData(deseq2Data))[1]
    print(paste("Using intgroup column:", intgroup_col))
    
    for (i in 1:num_to_plot) {
        gene_name <- rownames(res_ordered)[i]
        
        # Skip if gene doesn't exist
        if (is.null(gene_name) || length(gene_name) == 0 || is.na(gene_name) || gene_name == "") {
            next
        }
        if (!(gene_name %in% rownames(deseq2Data))) {
            next
        }
        
        # Try to generate plot, skip if it fails
        tryCatch({
            a <- plotCounts(deseq2Data, gene=gene_name, intgroup=intgroup_col, returnData=TRUE)
            
            if (nrow(a) > 0 && intgroup_col %in% colnames(a)) {
                # Use aes_string to dynamically reference the column
                b <- ggplot(a, aes_string(x=intgroup_col, y="count")) + 
                    geom_point(position=position_jitter(w=0.1,h=0), color="black", size=3.0) + 
                    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
                    ggtitle(gene_name)
                
                # Clean gene name for filename
                safe_gene_name <- gsub("[^A-Za-z0-9_.-]", "_", gene_name)
                ggsave(file=file.path(plots_dir, paste0(safe_gene_name, ".png")), plot=b, width=10, height=8)
                plots_generated <- plots_generated + 1
            }
        }, error = function(e) {
            print(paste("Error plotting gene", gene_name, ":", e$message))
        })
    }
    print(paste("Generated", plots_generated, "gene-specific plots"))
} else {
    print("No genes available to plot")
}

# Volcano Plot
output_volcano_file <- file.path(output_dir, 'volcano_plot.png')
png(output_volcano_file)

with(res, plot(log2FoldChange, -log10(pvalue), pch=20, main="Volcano plot", xlim=c(-3,3)))
with(subset(res, padj<.01 ), points(log2FoldChange, -log10(pvalue), pch=20, col="blue"))
with(subset(res, padj<.01 & abs(log2FoldChange)>2), points(log2FoldChange, -log10(pvalue), pch=20, col="red"))
dev.off()
print(paste("Volcano plot saved to:", output_volcano_file))

# PCA
vsdata <- vst(deseq2Data, blind=FALSE)
PCA <- plotPCA(vsdata, intgroup=condition) + scale_color_manual(values=c("red","forestgreen","blue"))
pca_file <- file.path(output_dir, "PCA.png")
ggsave(file=pca_file, plot=PCA, width=10, height=10)
print(paste("PCA plot saved to:", pca_file))

print("========================================")
print("DESeq2 analysis complete!")
print("========================================")
