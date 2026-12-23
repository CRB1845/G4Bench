"""Validate a manually exported G4RNA score table."""
import csv
import math
from Bio import SeqIO

ids = [record.id for record in SeqIO.parse("../../example_data/G4RNA/test.fasta", "fasta")]
if not ids or len(ids) != len(set(ids)):
    raise ValueError("Expected unique FASTA IDs")
scores = {}
with open("../../example_data/G4RNA/scores.tsv") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        key = row["id"]
        value = float(row["G4NN"])
        if key in scores or not math.isfinite(value):
            raise ValueError(f"Invalid or repeated score for {key}")
        scores[key] = value
if set(ids) != set(scores):
    raise ValueError("FASTA and score IDs differ")
with open("g4rna_prediction.csv", "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["id", "G4NN"])
    writer.writerows((key, scores[key]) for key in ids)
