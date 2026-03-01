library(DESeq2)
library(ggplot2)

source("config.R", local=TRUE)

# Read in the raw read counts
rawCounts <- read.csv(counts)

# Read in the sample mappings
sampleData <- read.csv(metadata)

### Construct DESEQDataSet Object

# Convert count data to a matrix of appropriate form that DEseq2 can read
geneID <- rawCounts$Gene.ID
sampleIndex <- grepl("SRR\\d+", colnames(rawCounts))
rawCounts <- as.matrix(rawCounts[,sampleIndex])
rownames(rawCounts) <- geneID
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

