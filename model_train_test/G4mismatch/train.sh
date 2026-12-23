#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
signal=G4mismatch/signal.bw
if [[ $# == 1 && "$1" == --geo-demo ]]; then
    signal=G4mismatch/geo_cpm.bw
    echo "Demo only: training on public GEO CPM signal"
elif [[ $# != 0 ]]; then
    echo "Usage: bash train.sh [--geo-demo]" >&2
    exit 2
fi
for input in train.bed reference/hg38.sizes "$signal" reference/hg38.fa; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
if [[ "$signal" == G4mismatch/geo_cpm.bw ]]; then
    results="$ROOT/results_geo_demo"
else
    results="$ROOT/results"
fi
mkdir -p "$results"
cd "$results"

# Measure fitting separately from feature extraction.
fit() {
    /usr/bin/time -v -o time.log "$@" >train.log 2>&1 || {
        echo "Training failed. See $results/train.log" >&2
        return 1
    }
}

python "$S/215bp.py" -i "$D/train.bed" -o windows.bed -c "$D/reference/hg38.sizes"
python "$S/train_g4mismatch_bdg.py" -t windows.bed -i "$D/$signal" -o signal.bed
# Mark unstranded signal explicitly for the five-column model reader.
awk 'BEGIN {OFS="\t"} {print $1,$2,$3,$4,"."}' signal.bed > unstranded.bed
awk '$1=="chr1" || $1=="chr22"' unstranded.bed > validation.bed
awk '$1!="chr1" && $1!="chr22"' unstranded.bed > fitting.bed
mkdir -p model

# Fit the model using the prepared training features.
fit python "$S/G4mismatch.py" -tp fitting.bed -vp validation.bed -gp "$D/reference/hg38.fa" -op "$PWD/model"
