#!/usr/bin/env Rscript

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript g4hunter_2.R <input> <output>")
}

input_file <- args[1]
output_file <- args[2]

source(Sys.getenv("G4HUNTER_R"))

# Read the data
RefSet <- read.table(input_file, header = FALSE)

# Add a third column
RefSet$G4Hscore <- NA

# Populate the third column with G4Hscore values
RefSet$G4Hscore <- sapply(RefSet[, 2], function(x) signif(G4Hscore(x), 3))

# Save results to a new file
write.table(RefSet, output_file, sep = '\t', col.names = TRUE, row.names = FALSE)

cat("G4Hunter scores saved to:")
