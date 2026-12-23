# Load the locally installed model and score one FASTA file.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Expected input FASTA and output path")
setwd(Sys.getenv("QUADRON_DIR"))
load("Quadron.lib")
Quadron(FastaFile = args[1], OutFile = args[2], nCPU = 4, SeqPartitionBy = 1000000)
