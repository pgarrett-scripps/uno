#!/bin/bash
# the first RT curve of all 12 anchor sets with 200 rt seeds (H4); one file per set
set -euo pipefail; export PATH=$HOME/.cargo/bin:$PATH RAYON_NUM_THREADS=${AJS_CPU:-8}; cd "$(dirname "$(realpath "$0")")/../.."
D=$HOME/Repos/uno-next/experiments/seed_collapse; mkdir -p "$D/ransac"; [ -d "$D/reference" ] || { mkdir "$D/reference"; $HOME/.local/bin/uv run -q --no-project --with numpy python tools/seed_collapse/reference.py; }
cargo build -q --release -p uno-ms-core --example ransac_seeds
for d in "$D"/q1.*; do n=$(basename "$d"); target/release/examples/ransac_seeds "$d"/diag/01.anchors.tsv "$d"/diag/02.curve.first.tsv "${n##*.}" 200 "$D/reference/$(cut -d. -f2 <<< "$n").tsv" > "$D/ransac/$n.tsv"; echo "$n same curve as the search"; done
