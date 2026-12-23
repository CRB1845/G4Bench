#!/usr/bin/env Rscript

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript test_seq_hg38.R <input.bed> <model> <output.csv>")
}

bed_file <- args[1]
model_file <- args[2]
output_file <- args[3]

# Set the working directory and library paths



# Load required libraries
library(rtracklayer)
library(BSgenome.Hsapiens.UCSC.hg38)
library(Biostrings)
library(DeepG4)
library(reticulate)

# Configure Python
use_python(Sys.which("python"), required = TRUE)


# Read BED intervals and extract sequences

BED <- import.bed(bed_file)
sequences <- getSeq(BSgenome.Hsapiens.UCSC.hg38, BED)



# Run DeepG4 predictions

predictions <- DeepG4(X = sequences, model = model_file)

# Preview the first few predictions

print(head(predictions))

# Save predictions
cat("Saving results to:")
write.csv(predictions, output_file, row.names = FALSE)

cat("DeepG4 prediction complete.\n")
