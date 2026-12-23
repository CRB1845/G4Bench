import pandas as pd
import numpy as np
import tensorflow as tf
from sklearn.metrics import roc_auc_score, precision_recall_curve, auc, classification_report
import os
import matplotlib.pyplot as plt
import argparse

# 1. Parse command-line arguments
def parse_args():
    parser = argparse.ArgumentParser(description="ATAC-seq Model Prediction")
    parser.add_argument('--model_path', type=str, required=True, help='Path to the model directory')
    parser.add_argument('--data_dir', type=str, required=True, help='Directory containing input data files')
    parser.add_argument('--output_dir', type=str, required=True, help='Directory to save the prediction results')
    return parser.parse_args()

# 2. Load the model
args = parse_args()

model_path = args.model_path
model = tf.keras.models.load_model(model_path)

# 3. Set data paths and chromosomes
chromosomes = ['chr2', 'chr21']  # Adjust the chromosome list as needed
data_dir = args.data_dir

# 4. Initialize data containers
inputs = []
labels = []

# 5. Load each chromosome
for chrn in chromosomes:
    seq_path = os.path.join(data_dir, f"{chrn}_seqs.npy")
    label_path = os.path.join(data_dir, f"{chrn}_labels.npy")
    epi_path = os.path.join(data_dir, f"{chrn}_epi.npy")

    if os.path.exists(seq_path) and os.path.exists(label_path) and os.path.exists(epi_path):
        seq_data = np.load(seq_path)         # shape: (N, 4, 1000)
        label_data = np.load(label_path)
        epi_data = np.load(epi_path)         # shape: (N, 1000)

        # Transpose (N, 4, 1000) to (N, 1000, 4) if needed
        if seq_data.shape[1] == 4 and seq_data.shape[2] == 1000:
            seq_data = np.transpose(seq_data, (0, 2, 1))

        # Reshape epigenetic features to (N, 1000, 1)
        epi_data_reshaped = epi_data[:, :, np.newaxis]

        # Combine features into (N, 1000, 5)
        combined_input = np.concatenate((seq_data, epi_data_reshaped), axis=-1)

        inputs.append(combined_input)
        labels.append(label_data)

# 6. Combine all data
inputs = np.concatenate(inputs, axis=0)              # (N, 1000, 5)
labels = np.concatenate(labels, axis=0).reshape(-1)

# 7. Convert to the model input shape (N, 5, 1000)
inputs = np.transpose(inputs, (0, 2, 1))  # from (N, 1000, 5) → (N, 5, 1000)

# 8. Binarize labels
labels_bin = labels.reshape(-1, 1)

# 9. Run predictions
print("Predicting...")
y_pred = model.predict(inputs, verbose=1)

# Flatten two-dimensional predictions
if y_pred.shape[-1] == 1:
    y_pred = y_pred.reshape(-1)

# 10. Evaluate the model
auc_score = roc_auc_score(labels_bin, y_pred)
precision, recall, _ = precision_recall_curve(labels_bin, y_pred)
prc_auc = auc(recall, precision)

print(f"AUC Score: {auc_score:.4f}")
print(f"PRC AUC: {prc_auc:.4f}")

# 11. Generate the classification report
print("\nClassification Report:")
y_pred_binary = (y_pred > 0.5).astype(int)
print(classification_report(labels_bin, y_pred_binary, digits=4))

# 12. Save predictions
output_df = pd.DataFrame({
    'True_Label': labels_bin.flatten(),
    'Predicted_Score': y_pred.flatten(),
    'Predicted_Label': y_pred_binary.flatten()
})

output_csv_path = os.path.join(args.output_dir)
output_df.to_csv(output_csv_path, index=False)
print(f"Predictions saved to {output_csv_path}")
