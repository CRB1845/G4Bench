#!/usr/bin/env python3
import pandas as pd
import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

def main():
    # === Define command-line arguments ===
    parser = argparse.ArgumentParser(description='Extract sequences from BED intervals and write FASTA')
    parser.add_argument('-b', '--bed', required=True, help='Input BED path')
    parser.add_argument('-o', '--output', required=True, help='Output FASTA path')
    
    args = parser.parse_args()
    
    # === Fixed parameters ===
    genome_fasta = "../../example_data/reference/hg38.fa"
    target_chr = "chr2,chr21"
    target_len = 215
    
    # === Load the genome ===
    genome = SeqIO.to_dict(SeqIO.parse(genome_fasta, "fasta"))
    
    # === Read BED intervals and select chromosomes ===
    df = pd.read_csv(args.bed, sep="\t", header=None, usecols=[0, 1, 2])
    df.columns = ["chr", "start", "end"]
    
    # Process multiple chromosomes
    target_chrs = [chr.strip() for chr in target_chr.split(',')]
    df = df[df["chr"].isin(target_chrs)]
    
    records = []
    for _, row in df.iterrows():
        mid = (row["start"] + row["end"]) // 2
        new_start = max(0, mid - target_len // 2)
        new_end = new_start + target_len

        if new_end > len(genome[row["chr"]].seq):
            continue

        seq = genome[row["chr"]].seq[new_start:new_end]
        original_name = f"{row['chr']}:{row['start']}-{row['end']}"  # Original coordinates
        records.append(SeqRecord(seq, id=original_name, description=""))
    
    SeqIO.write(records, args.output, "fasta")
    print(f"Saved {len(records)} sequences to {args.output}")

if __name__ == "__main__":
    main()
