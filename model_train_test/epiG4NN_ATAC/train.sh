#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in train.bed reference/hg38.fa ATAC/atac.bedGraph; do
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

python "$S/ex_1000.py" -i "$D/train.bed" -o train.1000.bed
mkdir -p train/tracks
awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)$/ {print > ("train/tracks/" $1 ".bedGraph")}' "$D/ATAC/atac.bedGraph"
python "$S/atac_npy_pre.py" \
    --hg38 "$D/reference/hg38.fa" \
    --bed train.1000.bed \
    --bedgraph_dir train/tracks \
    --output_dir train

# Fit the model using the prepared training features.
fit python "$S/train_epi.py" --inputs train/train_atac_1000nt --model_name model --output_dir "$PWD"
