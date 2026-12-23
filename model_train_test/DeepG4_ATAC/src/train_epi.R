# Load required libraries

library(rtracklayer)
library(BSgenome.Hsapiens.UCSC.hg38)
library(Biostrings)
library(DeepG4)
library(reticulate)

# Read command-line arguments
args <- commandArgs(trailingOnly = TRUE)

# Check the argument count
if (length(args) < 4) {
  stop("Usage: Rscript train_epi.R <positive.bed> <negative.bed> <output_model> <atac.bw>")
}

# Parse command-line arguments
positive_bed <- args[1]  # Positive BED path
negative_bed <- args[2]  # Negative BED path
output_model <- args[3]  # Output model path
ATAC_bw <- args[4]       # ATAC-seq bigWig path



use_python(Sys.which("python"), required = TRUE)

# 1. Load ATAC-seq data
ATAC <- import.bw(ATAC_bw)

# 2. Read positive and negative BED files
bed.pos <- import.bed(positive_bed)
bed.neg <- import.bed(negative_bed)

# 3. Generate labels
Y <- c(rep(1, length(bed.pos)), rep(0, length(bed.neg)))
BED <- c(bed.pos, bed.neg)

# 4. Prepare DeepG4 inputs
Input_DeepG4 <- DeepG4InputFromBED(BED = BED, ATAC = ATAC, GENOME = BSgenome.Hsapiens.UCSC.hg38)

# 5. Train the model
training <- DeepG4(X = Input_DeepG4[[1]], X.atac = Input_DeepG4[[2]], Y, 
                   retrain = TRUE, retrain.path = output_model)

# Print the saved model path
cat("Model saved to:", output_model, "\n")
