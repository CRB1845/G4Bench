#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from Bio import SeqIO
import numpy as np
import pandas as pd
import argparse
from tensorflow.keras.utils import to_categorical
from tensorflow.keras.models import load_model
import os

def one_hot_with_fold(seq, fold_file):
    trantab = str.maketrans('ACGTN', '01234')
    seq += 'ACGTN'
    data = list(seq.upper().translate(trantab))
    mat = to_categorical(data)[0:-5]
    mat = np.delete(mat, -1, -1)
    mat = mat.astype(np.uint8)

    # Load unpaired probabilities from the lunp file
    with open(fold_file, 'r') as f:
        lines = f.readlines()[2:]
    probs = [float(line.strip().split('\t')[1]) for line in lines]
    probs = np.c_[probs]  # (L, 1)
    
    # Combine one-hot encoding and the structure channel
    mat = np.append(mat, probs, axis=1)
    return mat

def parse_args():
    parser = argparse.ArgumentParser(description='Predict with fold model using fasta and lunp files')
    parser.add_argument('-f', '--fasta', required=True, help='Path to input fasta file')
    parser.add_argument('-m', '--model', required=True, help='Path to trained model (.h5)')
    parser.add_argument('-l', '--lunp_dir', required=True, help='Path to lunp files directory')
    parser.add_argument('-o', '--output', default='G4detector_prediction_with_fold.csv', help='Output CSV filename')
    return parser.parse_args()

def main():
    args = parse_args()

    sequences = []
    ids = []
    folds = []

    for record in SeqIO.parse(args.fasta, "fasta"):
        seq_id = record.id
        seq = str(record.seq)
        fold_id = seq_id.replace(':', '_')
        fold_file = os.path.join(args.lunp_dir, f"{fold_id}_lunp")

        if not os.path.isfile(fold_file):
            print(f"Warning: fold file not found for {fold_id}, skipping...")
            continue

        try:
            encoded = one_hot_with_fold(seq, fold_file)
            sequences.append(encoded)
            ids.append(seq_id)
            folds.append(fold_file)
        except Exception as e:
            print(f"Error processing {seq_id}: {e}")
            continue

    if len(sequences) == 0:
        print("No valid sequences processed. Exiting.")
        return

    x = np.array(sequences)
    model = load_model(args.model)
    predictions = model.predict(x).squeeze()

    df = pd.DataFrame({'id': ids, 'predicted': predictions})
    df.to_csv(args.output, index=False)
    print(f"Prediction completed. Results saved to {args.output}")

if __name__ == "__main__":
    main()
