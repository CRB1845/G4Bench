#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in test.bed reference/hg38.fa; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
: "${QUADRON_DIR:?Set QUADRON_DIR as described in Quadron/README.md}"
[[ -s "$QUADRON_DIR/Quadron.lib" ]] || { echo "Missing $QUADRON_DIR/Quadron.lib" >&2; exit 1; }

mkdir -p "$ROOT/results"
cd "$ROOT/results"

mkdir -p positive negative
python \
    "$S/pos_neg_fa.py" \
    "$D/test.bed" \
    "$D/reference/hg38.fa" \
    "$PWD/test_pos_sequences.fasta" \
    "$PWD/test_neg_sequences.fasta"
Rscript "$S/run_quadron.R" "$PWD/test_pos_sequences.fasta" "$PWD/test_pos_output.txt"
Rscript "$S/run_quadron.R" "$PWD/test_neg_sequences.fasta" "$PWD/test_neg_output.txt"
python \
    "$S/index_fa.py" --pos_input \
    "$PWD/test_pos_sequences.fasta" --neg_input \
    "$PWD/test_neg_sequences.fasta" --pos_output \
    "$PWD/positive/pos_merged_indexed.fasta" --neg_output \
    "$PWD/negative/neg_merged_indexed.fasta"
python \
    "$S/filtered.py" \
    "$PWD/test_pos_output.txt" \
    "$PWD/positive/pos_merged_indexed.fasta" \
    "$PWD/positive/pos_filtered_quadron_results.txt" \
    "$PWD/positive/pos_filtered_out_quadron_results.txt" \
    "$PWD/test_neg_output.txt" \
    "$PWD/negative/neg_merged_indexed.fasta" \
    "$PWD/negative/neg_filtered_quadron_results.txt" \
    "$PWD/negative/neg_filtered_out_quadron_results.txt"
python \
    "$S/clean.py" \
    "$PWD/positive/pos_filtered_quadron_results.txt" \
    "$PWD/positive/pos_quadron_cleaned_output.txt" \
    "$PWD/negative/neg_filtered_quadron_results.txt" \
    "$PWD/negative/neg_quadron_cleaned_output.txt"
python \
    "$S/max_score.py" \
    "$PWD/positive/pos_quadron_cleaned_output.txt" \
    "$PWD/positive/pos_merged_indexed.fasta" \
    "$PWD/positive/pos_filtered_max_score_per_region.txt" \
    "$PWD/negative/neg_quadron_cleaned_output.txt" \
    "$PWD/negative/neg_merged_indexed.fasta" \
    "$PWD/negative/neg_filtered_max_score_per_region.txt"
# Restore query IDs and score regions without hits as zero.
python "$S/region_scores.py"
