#!/usr/bin/env Rscript

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("Usage: Rscript test_epi.R <input.bed> <model> <output.csv> <atac.bw>")
}

bed_file <- args[1]
model_file <- args[2]
output_file <- args[3]
ATAC_bw <- args[4]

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
ATAC <- import.bw(ATAC_bw)
Input_DeepG4 <- DeepG4InputFromBED(BED=BED,
                                   ATAC = ATAC,
                                   GENOME=BSgenome.Hsapiens.UCSC.hg38,
                                   use.bg = FALSE)
#Input_DeepG4
predictions <- DeepG4(X=Input_DeepG4[[1]],X.atac = Input_DeepG4[[2]],model= model_file)

print(head(predictions))

# Save predictions
cat("Saving results to:")
write.csv(predictions, output_file, row.names = FALSE)

cat("DeepG4 prediction complete.\n")
