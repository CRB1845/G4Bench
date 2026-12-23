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

g4beacon seqFeatureConstruct \
    -i "$D/train_pos.bed" \
    -obi train_pos.extended.bed \
    -oseq train_pos.csv \
    -fi "$D/reference/hg38.fa"
g4beacon atacFeatureConstruct \
    -p 8 \
    --g4Input train_pos.extended.bed \
    --envInput "$D/ATAC/atac.bw" \
    --csvOutput train_pos.atac.csv
g4beacon seqFeatureConstruct \
    -i "$D/train_neg.bed" \
    -obi train_neg.extended.bed \
    -oseq train_neg.csv \
    -fi "$D/reference/hg38.fa"
g4beacon atacFeatureConstruct \
    -p 8 \
    --g4Input train_neg.extended.bed \
    --envInput "$D/ATAC/atac.bw" \
    --csvOutput train_neg.atac.csv
mkdir -p model

# Fit the model using the prepared training features.
fit g4beacon trainOwnData \
    --vg4seqCSV train_pos.csv \
    --ug4seqCSV train_neg.csv \
    --vg4atacCSV train_pos.atac.csv \
    --ug4atacCSV train_neg.atac.csv \
    --norm \
    --oname benchmark \
    --outdir "$PWD/model"
