import numpy as np
import tensorflow as tf
from sklearn.metrics import roc_auc_score, precision_recall_curve, auc, classification_report
import os
import matplotlib.pyplot as plt
from tqdm import tqdm
import pandas as pd
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description='Model evaluation script')
    parser.add_argument('--model', required=True, type=str, help='Path to the trained model directory')
    parser.add_argument('--test', required=True, type=str, help='Path to the test data directory')
    parser.add_argument('--output', required=True, type=str, help='Path to save the output CSV file')
    parser.add_argument('--chromosomes', nargs='+', default=['chr2','chr21'], help='List of chromosomes to evaluate')
    return parser.parse_args()

def main():
    args = parse_args()
    
    # Load the model
    model = tf.keras.models.load_model(args.model)

    # Collect inputs and labels
    seqs = []
    labels = []

    # Load data for each chromosome
    for chrn in args.chromosomes:
        seq_path = os.path.join(args.test, f"{chrn}_seqs.npy")
        label_path = os.path.join(args.test, f"{chrn}_labels.npy")

        if os.path.exists(seq_path) and os.path.exists(label_path):
            seq_data = np.load(seq_path)
            label_data = np.load(label_path)
            
            seqs.append(seq_data)
            labels.append(label_data)
        else:
            print(f"Warning: Data files for {chrn} not found in {args.test}")

    if len(seqs) == 0:
        print("Error: No data files found. Please check the data directory and chromosome list.")
        return

    # Combine sequences and labels across chromosomes
    seqs = np.concatenate(seqs, axis=0)
    labels = np.concatenate(labels, axis=0)

    # Binarize labels
    labels_bin = labels.reshape(-1, 1)

    # Predict probabilities
    print("Running predictions...")
    y_pred = model.predict(seqs)

    # Compute the area under the ROC curve
    auc_score = roc_auc_score(labels_bin, y_pred)
    print(f"AUC Score: {auc_score}")

    # Compute the precision-recall curve
    precision, recall, _ = precision_recall_curve(labels_bin, y_pred)
    prc_auc = auc(recall, precision)
    print(f"PRC AUC: {prc_auc}")

    # Apply the classification threshold to predicted probabilities
    y_pred_binary = (y_pred > 0.5).astype(int)

    # Write the three prediction columns to CSV
    output_df = pd.DataFrame({
        'True_Label': labels_bin.flatten(),
        'Predicted_Score': y_pred.flatten(),
        'Predicted_Label': y_pred_binary.flatten()
    })

    # Ensure the output directory exists
    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    output_df.to_csv(args.output, index=False)
    print(f"Predictions saved to {args.output}")

if __name__ == "__main__":
    main()
