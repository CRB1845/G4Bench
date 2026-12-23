import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import sys

def main():
    # === Validate arguments ===
    # The fourth argument is optional and defaults to 215 bp
    if len(sys.argv) < 4 or len(sys.argv) > 5:
        # print("Usage: python script.py <bed_file> <genome_fasta> <output_fasta> [target_length]")
        # print("Example: python script.py input.bed hg38.fasta output.fa 215")
        sys.exit(1)
    
    bed_file = sys.argv[1]
    genome_fasta = sys.argv[2]
    output_fasta = sys.argv[3]
    target_len = int(sys.argv[4]) if len(sys.argv) == 5 else 215  # Default length is 215 bp

    print(f"Target sequence length: {target_len}")

    # === Load the reference genome ===
    print("Loading reference genome...")
    try:
        genome = SeqIO.to_dict(SeqIO.parse(genome_fasta, "fasta"))
    except FileNotFoundError:
        print(f"Error: reference genome file not found: {genome_fasta}")
        sys.exit(1)
    
    # === Read the BED file ===
    try:
        df = pd.read_csv(bed_file, sep="\t", header=None, usecols=[0, 1, 2])
        df.columns = ["chr", "start", "end"]
    except FileNotFoundError:
        print(f"Error: BED file not found: {bed_file}")
        sys.exit(1)
    
    records = []
    skipped_chr = set()
    
    for _, row in df.iterrows():
        chrom = row["chr"]
        start = int(row["start"])
        end = int(row["end"])
        
        if chrom not in genome:
            skipped_chr.add(chrom)
            continue

        mid = (start + end) // 2
        new_start = max(0, mid - target_len // 2)
        new_end = new_start + target_len

        if new_end > len(genome[chrom].seq):
            continue

        seq = genome[chrom].seq[new_start:new_end].upper()
        name = f"{chrom}:{start}-{end}"
        records.append(SeqRecord(seq, id=name, description=""))
    
    # === Write one line per FASTA sequence ===
    print(f"Saving {len(records)} sequences to {output_fasta}...")
    with open(output_fasta, "w") as f:
        for record in records:
            f.write(f">{record.id}\n{str(record.seq)}\n")

    print(f" Saved {len(records)} sequences to {output_fasta}")
    
    if skipped_chr:
        print(f" Skipped chromosomes not in reference: {', '.join(sorted(skipped_chr))}")

if __name__ == "__main__":
    main()
