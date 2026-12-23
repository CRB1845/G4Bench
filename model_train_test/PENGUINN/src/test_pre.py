import argparse
from pybedtools import BedTool
from Bio import SeqIO
from Bio.Seq import Seq

def parse_args():
    parser = argparse.ArgumentParser(description='Extract centered sequences from BED file')
    parser.add_argument('--bed', required=True, type=str, help='Input BED file path')
    parser.add_argument('--fasta', required=True, type=str, help='Reference genome FASTA file path')
    parser.add_argument('--output', required=True, type=str, help='Output FASTA file path')
    return parser.parse_args()

def get_centered_sequence(fasta_sequences, chrom, start, end, length=200):
    flank = length // 2
    center = (start + end) // 2
    new_start = max(center - flank, 0)
    new_end = center + flank
    if chrom not in fasta_sequences:
        return None
    genome_seq = fasta_sequences[chrom].seq
    if new_end > len(genome_seq):
        return None
    return str(genome_seq[new_start:new_end]).upper()

def main():
    args = parse_args()
    
    # Input paths
    bed_file_path = args.bed
    fasta_file_path = args.fasta
    output_file_path = args.output

    # Load BED intervals and genome sequences
    # print(f"Loading BED file: {bed_file_path}")
    bed = BedTool(bed_file_path)
    # print(f"Loading FASTA file: {fasta_file_path}")
    fasta_sequences = SeqIO.to_dict(SeqIO.parse(fasta_file_path, "fasta"))

    # Extract centered 200 bp sequences
    # print("Extracting centered sequences of length 200bp")
    with open(output_file_path, "w") as output_file:
        for i, interval in enumerate(bed):
            chrom = interval.chrom
            start = int(interval.start)
            end = int(interval.end)

            # Column 4 (index 3) contains the label
            label = interval.fields[3]

            seq = get_centered_sequence(fasta_sequences, chrom, start, end, 200)
            if seq and len(seq) == 200:
                output_file.write(f">{label}\n{seq}\n")
            elif seq:
                print(f"Warning: Sequence length mismatch for {chrom}:{start}-{end}. Expected 200, got {len(seq)}")

    print(f"FASTA file saved to {output_file_path}")

if __name__ == "__main__":
    main()
