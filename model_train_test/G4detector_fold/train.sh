#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in train_pos.bed train_neg.bed reference/hg38.fa; do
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

mkdir -p models plots predictions plots_arrays/{roc,pr} plot_arrays/{roc,pr}
python "$S/train_215.py" "$D/train_pos.bed" "$D/reference/hg38.fa" train_pos.fa 215
mkdir -p train_pos_lunp
(cd train_pos_lunp && RNAplfold -u 1 < ../train_pos.fa)
python "$S/train_215.py" "$D/train_neg.bed" "$D/reference/hg38.fa" train_neg.fa 215
mkdir -p train_neg_lunp
(cd train_neg_lunp && RNAplfold -u 1 < ../train_neg.fa)

# Fit the model using the prepared training features.
fit python "$S/g4_fold.py" -p train_pos.fa -n train_neg.fa -fp train_pos_lunp -fn train_neg_lunp
[[ -e models/benchmark ]]
