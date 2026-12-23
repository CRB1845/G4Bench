import pandas as pd
from Bio import SeqIO
import sys

def main():
    # === Validate arguments ===
    if len(sys.argv) < 4 or len(sys.argv) > 5:
        # print("Usage: python script.py <bed_file> <genome_fasta> <output_csv> [target_length]")
        # print("Example: python script.py input.bed hg38.fasta output.csv 215")
        sys.exit(1)
    
    bed_file = sys.argv[1]
    genome_fasta = sys.argv[2]
    output_csv = sys.argv[3]
    target_len = int(sys.argv[4]) if len(sys.argv) == 5 else 215  # Default length is 215 bp
    
    # print(f"Target sequence length: {target_len}")

    # === Load the reference genome ===
    print("Loading reference genome...")
    try:
        genome = SeqIO.to_dict(SeqIO.parse(genome_fasta, "fasta"))
    except FileNotFoundError:
        print(f"Error: reference genome file not found: {genome_fasta}")
        sys.exit(1)
    
    # === Read the BED file ===
    try:
        df = pd.read_csv(bed_file, sep="\t", header=None, usecols=[0, 1, 2, 3])
        df.columns = ["chr", "start", "end","label"]
    except FileNotFoundError:
        print(f"Error: BED file not found: {bed_file}")
        sys.exit(1)
    
    # print(f"Read {len(df)} intervals.")

    sequences = []
    skipped_chr = set()
    
    # === Extract sequences ===
    for _, row in df.iterrows():
        chrom = row["chr"]
        start = int(row["start"])
        end = int(row["end"])
        label = row["label"]
        
        if chrom not in genome:
            skipped_chr.add(chrom)
            continue

        mid = (start + end) // 2
        new_start = max(0, mid - target_len // 2)
        new_end = new_start + target_len

        # Skip intervals beyond the chromosome end
        if new_end > len(genome[chrom].seq):
            continue

        seq = str(genome[chrom].seq[new_start:new_end]).upper()
        sequences.append({
            "sequence": seq,
            "chr": chrom,
            "start": start,
            "end": end,
            "label": label  # Use 0 or another label if needed
        })
    
    # === Write CSV ===
    if sequences:
        out_df = pd.DataFrame(sequences)
        out_df.to_csv(output_csv, index=False)
        print(f"Saved {len(out_df)} sequences to {output_csv}")
    else:
        print("No valid sequences were extracted. No output file was created.")

    if skipped_chr:
        print(f"Chromosomes missing from the reference genome: {', '.join(sorted(skipped_chr))}")

if __name__ == "__main__":
    main()
