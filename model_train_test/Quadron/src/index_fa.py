#!/usr/bin/env python3
import sys
import argparse
from Bio import SeqIO

def process_and_index_fasta(input_fasta, output_fasta, start_index=1):
    'Reindex FASTA records by sequence length.'
    current_index = start_index
    new_records = []

    for record in SeqIO.parse(input_fasta, "fasta"):
        seq_len = len(record.seq)
        start = current_index
        end = current_index + seq_len - 1
        new_id = f"{start}-{end}"

        new_record = record[:]
        new_record.id = new_id
        new_record.description = ""
        new_record.seq = record.seq

        new_records.append(new_record)
        current_index = end + 1

    with open(output_fasta, "w") as out_f:
        SeqIO.write(new_records, out_f, "fasta")

    print(f"Indexed {input_fasta} in {output_fasta} ({len(new_records)} sequences)")

def main():
    parser = argparse.ArgumentParser(description='Reindex FASTA sequences')
    parser.add_argument('--pos_input', required=True, help='Input FASTA for positive samples')
    parser.add_argument('--neg_input', required=True, help='Input FASTA for negative samples')
    parser.add_argument('--pos_output', required=True, help='Output FASTA for positive samples')
    parser.add_argument('--neg_output', required=True, help='Output FASTA for negative samples')
    parser.add_argument('--start_index', type=int, default=1, help='Starting index (default 1)')
    
    args = parser.parse_args()
    
    # Process positive samples
    process_and_index_fasta(args.pos_input, args.pos_output, args.start_index)
    
    # Process negative samples
    process_and_index_fasta(args.neg_input, args.neg_output, args.start_index)
    
    print("Processing complete.")

if __name__ == "__main__":
    main()
