#!/usr/bin/env python3
import argparse
import os
import pandas as pd
from pyfaidx import Fasta
import pyBigWig

# ========================
# Parse arguments
# ========================
parser = argparse.ArgumentParser(
    description="Filter BED intervals by genome bounds, N content and bigWig coverage"
)
parser.add_argument("-i", "--input", required=True, help="Input BED file")
parser.add_argument("-o", "--output", required=True, help="Output BED file")
parser.add_argument(
    "-g", "--genome",
    default="../../example_data/reference/hg38.fa",
    help="Reference FASTA (hg38)"
)
parser.add_argument(
    "-b", "--bigwig",
    required=True,
    help="ATAC-seq bigWig file"
)
parser.add_argument(
    "-n", "--max-n-ratio",
    type=float,
    default=0.1,
    help="Maximum fraction of N bases (default 0.1)"
)

args = parser.parse_args()

# ========================
# Load resources
# ========================
print("Loading the reference genome...")
genome = Fasta(args.genome)

print("Loading the bigWig track...")
bw = pyBigWig.open(args.bigwig)
bw_chroms = bw.chroms()   # dict: chr -> length

# ========================
# Helper functions
# ========================
def n_content(seq: str) -> float:
    if len(seq) == 0:
        return 1.0
    return seq.upper().count("N") / len(seq)

def genome_valid(genome, chrom, start, end):
    'Check whether the interval lies within the reference FASTA.'
    try:
        if start < 0 or end > len(genome[chrom]):
            return False
        return True
    except Exception:
        return False

def bigwig_has_signal(bw, chrom, start, end):
    'Check bigWig coverage for the interval.'
    if chrom not in bw_chroms:
        return False

    chrom_len = bw_chroms[chrom]
    if start >= chrom_len:
        return False

    end = min(end, chrom_len)

    try:
        val = bw.stats(chrom, start, end, type="mean")[0]
        return val is not None
    except RuntimeError:
        return False

# ========================
# Main workflow
# ========================
bed = pd.read_csv(args.input, sep="\t", header=None)
bed.columns = ["chr", "start", "end"] + \
    [f"col{i}" for i in range(4, bed.shape[1] + 1)]

kept = []
removed_genome = 0
removed_n = 0
removed_bw = 0

for _, row in bed.iterrows():
    chrom = row["chr"]
    start = int(row["start"])
    end = int(row["end"])

    # 1. Check chromosome boundaries
    if not genome_valid(genome, chrom, start, end):
        removed_genome += 1
        continue

    seq = genome[chrom][start:end].seq.upper()

    # 2. Filter by the fraction of N bases
    if n_content(seq) > args.max_n_ratio:
        removed_n += 1
        continue

    # 3. Check bigWig coverage
    if not bigwig_has_signal(bw, chrom, start, end):
        removed_bw += 1
        continue

    kept.append(row)

# ========================
# Output
# ========================
out_df = pd.DataFrame(kept)
out_df.to_csv(args.output, sep="\t", header=False, index=False)

bw.close()

print("======================================")
print(f"Input BED: {os.path.basename(args.input)}")
print(f"Intervals retained: {len(out_df)}")
print(f"Removed outside genome bounds: {removed_genome}")
print(f"Removed for high N content: {removed_n}")
print(f"Removed for missing bigWig coverage: {removed_bw}")
print("======================================")
print(f"Output file: {args.output}")
