"""Restore query IDs after scanning two concatenated FASTA files."""
import csv
from bisect import bisect_right
from Bio import SeqIO


def score_regions(group, prefix):
    records = list(SeqIO.parse(f"test_{prefix}_sequences.fasta", "fasta"))
    starts = []
    offset = 1
    for record in records:
        starts.append(offset)
        offset += len(record)
    hits = {}
    path = f"{group}/{prefix}_filtered_max_score_per_region.txt"
    with open(path) as handle:
        for hit in csv.DictReader(handle, delimiter="\t"):
            start, end = int(hit["Start"]), int(hit["End"])
            i = bisect_right(starts, start) - 1
            if i >= 0 and start <= end < starts[i] + len(records[i]):
                hits[i] = max(hits.get(i, float("-inf")), float(hit["Score"]))
    for i, record in enumerate(records):
        yield record.id, hits.get(i, 0.0)


rows = list(score_regions("positive", "pos")) + list(score_regions("negative", "neg"))
rows.sort(key=lambda row: int(row[0].split("_", 2)[1]))
with open("quadron_prediction.tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["query_id", "score"])
    writer.writerows(rows)
