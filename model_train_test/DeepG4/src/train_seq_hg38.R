#!/usr/bin/env Rscript

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript train_seq_hg38.R <positive.bed> <negative.bed> <output_model>")
}

positive_bed <- args[1]
negative_bed <- args[2]
output_model <- args[3]

# Set the working directory and library paths



# Load required libraries
library(Biostrings)
library(DeepG4)
library(rsample)
library(rtracklayer)
library(BSgenome.Hsapiens.UCSC.hg38)
library(reticulate)

# Configure Python
use_python(Sys.which("python"), required = TRUE)


# Read the BED file

bed.pos <- import.bed(positive_bed)
bed.neg <- import.bed(negative_bed)
BED <- c(bed.pos, bed.neg)
Y <- c(rep(1, length(bed.pos)), rep(0, length(bed.neg)))



# Use an all-zero ATAC track as a placeholder

ATAC_fake <- BED
mcols(ATAC_fake)$score <- rep(0, length(ATAC_fake))

# Prepare model inputs

Input_DeepG4 <- DeepG4InputFromBED(
  BED = BED,
  ATAC = ATAC_fake,
  GENOME = BSgenome.Hsapiens.UCSC.hg38,
  use.bg = FALSE  # Disable background normalization to avoid 0/0
)

# Train without ATAC features

training <- DeepG4(
  X = Input_DeepG4[[1]],
  X.atac = NULL,
  Y = Y,
  retrain = TRUE,
  retrain.path = output_model
)

cat("DeepG4 training complete. Model saved to:")
