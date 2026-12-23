#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in train_pos.bed train_neg.bed reference/hg38.fa ATAC/atac.bw; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
mkdir -p "$ROOT/results"
cd "$ROOT/results"

# Measure fitting separately from feature extraction.
fit() {
    /usr/bin/time -v -o time.log "$@" >train.log 2>&1 || {
        echo "Training failed. See results/train.log" >&2
        return 1
    }
}

python "$S/ex_201bp.py" -i "$D/train_pos.bed" -o train_pos.201.bed
python "$S/clean_atac.py" -i train_pos.201.bed -o train_pos.clean.bed -g "$D/reference/hg38.fa" -b "$D/ATAC/atac.bw"
python "$S/ex_201bp.py" -i "$D/train_neg.bed" -o train_neg.201.bed
python "$S/clean_atac.py" -i train_neg.201.bed -o train_neg.clean.bed -g "$D/reference/hg38.fa" -b "$D/ATAC/atac.bw"

# Fit the model using the prepared training features.
fit Rscript "$S/train_epi.R" train_pos.clean.bed train_neg.clean.bed "$PWD/model.hdf5" "$D/ATAC/atac.bw"
