import argparse
from pybedtools import BedTool
from pyfaidx import Fasta
import os

def parse_args():
    parser = argparse.ArgumentParser(description='Extract sequences from BED file for G4Hunter')
    parser.add_argument('--bed', required=True, type=str, help='Input BED file path')
    parser.add_argument('--fasta', required=True, type=str, help='Reference genome FASTA file path')
    parser.add_argument('--output', required=True, type=str, help='Output text file path')
    return parser.parse_args()

def extract_simple_format(bed_file, fasta_file, output_file):
    genome = Fasta(fasta_file)
    bed = BedTool(bed_file)
    
    # Create the output directory
    output_dir = os.path.dirname(output_file)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    
    with open(output_file, 'w') as out:
        for interval in bed:
            chrom = interval.chrom
            start = interval.start
            end = interval.end
            try:
                seq = genome[chrom][start:end].seq.upper()
                region_id = f"{chrom}:{start}-{end}"
                out.write(f"{region_id}\t{seq}\n")
            except Exception as e:
                print(f"Skipping {chrom}:{start}-{end}: {e}")

def main():
    args = parse_args()
    
    
    
    extract_simple_format(args.bed, args.fasta, args.output)
    
    print(f"Samples saved to {args.output}")

if __name__ == "__main__":
    main()
