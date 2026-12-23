#!/usr/bin/env python3
from pyfaidx import Fasta
import pandas as pd
import os
import argparse

# Define command-line arguments
parser = argparse.ArgumentParser(description='Filter BED intervals by the fraction of N bases')
parser.add_argument('--input', '-i', required=True, help='Input BED path')
parser.add_argument('--output', '-o', required=True, help='Output BED path')
parser.add_argument('--genome', '-g', default="../../example_data/reference/hg38.fa", help='Reference genome FASTA path')
parser.add_argument('--max-n-ratio', '-n', type=float, default=0.1, help='Maximum fraction of N bases (default 0.1)')
args = parser.parse_args()

input_bed = args.input
output_bed = args.output
ref_genome_path = args.genome
max_n_ratio = args.max_n_ratio

# ==== Load the reference genome ====
genome = Fasta(ref_genome_path)

# ==== Helper functions ====
def n_content(sequence: str) -> float:
    n_count = sequence.upper().count('N')
    return n_count / len(sequence) if len(sequence) > 0 else 1.0

def filter_bed_by_n_content(bed_path, output_path, max_n_ratio=0.1):
    bed = pd.read_csv(bed_path, sep="\t", header=None)
    bed.columns = ['chr', 'start', 'end'] + [f'col{i}' for i in range(4, bed.shape[1]+1)]

    kept = []
    removed = 0
    for _, row in bed.iterrows():
        chrom, start, end = row['chr'], int(row['start']), int(row['end'])
        try:
            seq = genome[chrom][start:end].seq.upper()
            if start >= 0 and end <= len(genome[chrom]) and n_content(seq) <= max_n_ratio:
                kept.append(row)
            else:
                removed += 1
        except KeyError:
            print(f"Skipping {chrom} because it is absent from the reference genome")
        except Exception as e:
            print(f"Failed to read {chrom}:{start}-{end}: {e}")

    clean_bed = pd.DataFrame(kept)
    clean_bed.to_csv(output_path, sep="\t", header=False, index=False)
    print(f"{os.path.basename(bed_path)}: kept {len(clean_bed)} intervals and removed {removed} with more than {max_n_ratio*100:.0f}% N bases")

# ==== Run the filter ====
filter_bed_by_n_content(input_bed, output_bed, max_n_ratio)
