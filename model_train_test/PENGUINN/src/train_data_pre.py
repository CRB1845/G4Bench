import argparse
from pybedtools import BedTool
from Bio import SeqIO
from Bio.Seq import Seq

def parse_args():
    parser = argparse.ArgumentParser(description='Extract centered sequences from BED file and save as tab-separated file')
    parser.add_argument('--bed', required=True, type=str, help='Input BED file path')
    parser.add_argument('--fasta', required=True, type=str, help='Reference genome FASTA file path')
    parser.add_argument('--output', required=True, type=str, help='Output text file path')
    return parser.parse_args()

def get_centered_sequence(fasta_sequences, chrom, start, end):
    center = (start + end) // 2
    new_start = max(center - 100, 0)
    new_end = center + 100
    if chrom not in fasta_sequences:
        return None
    full_seq = fasta_sequences[chrom].seq
    if new_end > len(full_seq):
        return None
    return str(full_seq[new_start:new_end]).upper()

def main():
    args = parse_args()
    
    # File paths
    bed_file_path = args.bed
    fasta_file_path = args.fasta
    output_file_path = args.output

    # Read BED and FASTA files
    # print(f"Loading BED file: {bed_file_path}")
    bed = BedTool(bed_file_path)
    # print(f"Loading FASTA file: {fasta_file_path}")
    fasta_sequences = SeqIO.to_dict(SeqIO.parse(fasta_file_path, "fasta"))

    # Process sequences and write the output
    # print("Extracting centered sequences of length 200bp")
    with open(output_file_path, "w") as output_file:
        for interval in bed:
            chrom = interval.chrom
            start = int(interval.start)
            end = int(interval.end)
            label = interval.fields[3]  # Column 4 contains the label

            seq = get_centered_sequence(fasta_sequences, chrom, start, end)
            if seq and len(seq) == 200:
                output_file.write(f"{seq}\t{label}\n")

    print("Extracted sequences saved to:", output_file_path)

    

if __name__ == "__main__":
    main()
