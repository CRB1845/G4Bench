#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in test.bed reference/hg38.fa ATAC/atac.bedGraph; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
mkdir -p "$ROOT/results"
cd "$ROOT/results"

python "$S/ex_1000.py" -i "$D/test.bed" -o test.1000.bed
mkdir -p test/tracks
awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)$/ {print > ("test/tracks/" $1 ".bedGraph")}' "$D/ATAC/atac.bedGraph"
python "$S/atac_npy_pre.py" \
    --hg38 "$D/reference/hg38.fa" \
    --bed test.1000.bed \
    --bedgraph_dir test/tracks \
    --output_dir test
python "$S/test_epi.py" \
    --model_path model/checkpoint \
    --data_dir test/train_atac_1000nt \
    --output_dir "$PWD/epig4nn_atac_prediction.csv"
