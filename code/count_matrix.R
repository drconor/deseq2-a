library(DESeq2)
library(ggplot2)

source("config.R", local=TRUE)

# Read in the raw read counts
# featureCounts files are tab-delimited with comment header
rawCounts <- read.table(counts, header=TRUE, sep="\t", comment.char="#", stringsAsFactors=FALSE)

# Read in the sample mappings
# Check if metadata file exists, otherwise create hardcoded metadata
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

### Construct DESEQDataSet Object

# Convert count data to a matrix of appropriate form that DEseq2 can read
geneID <- rawCounts$Geneid
sampleIndex <- grepl("SRR\\d+", colnames(rawCounts))
rawCounts <- as.matrix(rawCounts[,sampleIndex])
rownames(rawCounts) <- geneID

# Extract sample IDs from column names (they contain full paths)
# Example: "../data/SRR12553601Aligned.sortedByCoord.out/SRR12553601Aligned.sortedByCoord.out.bam"
sample_ids <- colnames(rawCounts)
# Extract just the SRR ID using regex
sample_ids <- sub(".*(SRR\\d+).*", "\\1", sample_ids)
colnames(rawCounts) <- sample_ids

print("Count matrix sample IDs:")
print(colnames(rawCounts))
head(rawCounts)

# Convert sample variable mappings to an appropriate form that DESeq2 can read
head(sampleData)
rownames(sampleData) <- sampleData$Run

# Check if the metadata has the old column structure or the new simpler structure
if ("Sample.Characteristic.biopsy.site." %in% colnames(sampleData)) {
    # Old structure - keep original behavior
    keep <- c("Sample.Characteristic.biopsy.site.", "Sample.Characteristic.individual.")
    sampleData <- sampleData[,keep]
    colnames(sampleData) <- c("tissueType", "individualID")
    sampleData$individualID <- factor(sampleData$individualID)
} else {
    # New structure - keep condition column and any others except Run
    keep_cols <- setdiff(colnames(sampleData), "Run")
    sampleData <- sampleData[, keep_cols, drop=FALSE]
    # Convert all columns to factors
    for (col in colnames(sampleData)) {
        sampleData[[col]] <- factor(sampleData[[col]])
    }
}
head(sampleData)

# Put the columns of the count data in the same order as rows names of the sample mapping, then make sure it worked
rawCounts <- rawCounts[,unique(rownames(sampleData))]
all(colnames(rawCounts) == rownames(sampleData))

# Create the DEseq2DataSet object
# Build design formula based on condition_name parameter
if (condition_name %in% colnames(sampleData)) {
    design_formula <- as.formula(paste("~", condition_name))
} else {
    # Fallback: use the first column as condition
    design_formula <- as.formula(paste("~", colnames(sampleData)[1]))
    warning(paste("Condition", condition_name, "not found in metadata. Using", colnames(sampleData)[1]))
}
print(paste("Design formula:", deparse(design_formula)))

deseq2Data <- DESeqDataSetFromMatrix(countData=rawCounts, colData=sampleData, design=design_formula)

condition = condition_name
#tissueType

source("filter_plot.R", local=TRUE)

