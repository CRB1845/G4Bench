#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in test.bed reference/hg38.fa ATAC/atac.bw; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
mkdir -p "$ROOT/results"
cd "$ROOT/results"

g4beacon seqFeatureConstruct -i "$D/test.bed" -obi test.extended.bed -oseq test.csv -fi "$D/reference/hg38.fa"
g4beacon atacFeatureConstruct \
    -p 8 \
    --g4Input test.extended.bed \
    --envInput "$D/ATAC/atac.bw" \
    --csvOutput test.atac.csv
g4beacon getActiveG4s \
    --seqCSV test.csv \
    --atacCSV test.atac.csv \
    --originBED test.extended.bed \
    --model model/benchmark.checkpoint.joblib \
    -o g4beacon_atac_prediction.bed
