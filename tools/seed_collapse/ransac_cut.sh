#!/bin/bash
# the 200-seed test on the anchors with the top 100k cut (H6), and on C02, C04 and 200pg
set -euo pipefail; export PATH=$HOME/.cargo/bin:$PATH RAYON_NUM_THREADS=${AJS_CPU:-8}; cd "$(dirname "$(realpath "$0")")/../.."
D=$HOME/Repos/uno-next/experiments/seed_collapse; mkdir -p "$D/ransac_cut"
for d in "$D"/q4.* "$D"/q1.C0* "$D"/q1.200pg.*; do n=$(basename "$d"); r=$(cut -d. -f2 <<< "$n"); [ -e "$D/reference/$r.tsv" ] || $HOME/.local/bin/uv run -q --no-project --with numpy python tools/seed_collapse/reference.py "$r"
  target/release/examples/ransac_seeds "$d"/diag/01.anchors.tsv "$d"/diag/02.curve.first.tsv "${n##*.}" 200 "$D/reference/$r.tsv" > "$D/ransac_cut/$n.tsv"; done
