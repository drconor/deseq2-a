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
    
    # Read in the raw read counts
    rawCounts <- read.table(counts, header=TRUE, sep="\t", comment.char="#", stringsAsFactors=FALSE)
    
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
    
    # Convert count data to a matrix
    geneID <- rawCounts$Geneid
    sampleIndex <- grepl("SRR\\d+", colnames(rawCounts))
    rawCounts <- as.matrix(rawCounts[,sampleIndex])
    rownames(rawCounts) <- geneID
    
    # Extract sample IDs from column names
    sample_ids <- colnames(rawCounts)
    sample_ids <- sub(".*(SRR\\d+).*", "\\1", sample_ids)
    colnames(rawCounts) <- sample_ids
    
    print("Count matrix sample IDs:")
    print(colnames(rawCounts))
    head(rawCounts)
    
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
    
    # Create DESeq2 dataset
    if (condition_name %in% colnames(sampleData)) {
        design_formula <- as.formula(paste("~", condition_name))
    } else {
        design_formula <- as.formula(paste("~", colnames(sampleData)[1]))
        warning(paste("Condition", condition_name, "not found in metadata. Using", colnames(sampleData)[1]))
    }
    print(paste("Design formula:", deparse(design_formula)))
    
    deseq2Data <- DESeqDataSetFromMatrix(countData=rawCounts, colData=sampleData, design=design_formula)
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

# Sort by p-value
res <- deseq2Results[order(deseq2Results$padj),]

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

for (i in 1:plots) {
    a <- plotCounts(deseq2Data, gene=res@rownames[i], intgroup=condition, returnData=TRUE)
    
    b <- ggplot(a, aes(x=condition, y=count)) + 
        geom_point(position=position_jitter(w=0.1,h=0), color="black", size=3.0) + 
        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
    
    ggsave(file=file.path(plots_dir, paste0(res@rownames[i], ".png")), plot=b, width=10, height=8)
}
print(paste("Generated", plots, "gene-specific plots"))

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
