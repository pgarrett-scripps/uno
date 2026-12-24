#!/bin/bash
# the `offset` variant: variant_offset.sh PICKER SEED NAME: k100 with the file's own MS1 offset removed
set -euo pipefail; O=$HOME/Repos/uno-next/experiments/instruments; H=$(dirname "$(realpath "$0")"); d=$O/search/offset/seed$2; mkdir -p "$d"
f=$d/$3.cut.tsv; uv run -q --no-project --with polars python "$H/cut_features.py" "$O/diag/features/$1/$3/features.tsv" "$f" 100000 0
v=$(uv run -q --no-project --with numpy --with scipy python "$H/offset.py" --value "$f"); echo "$v" > "$d/$3.offset"; echo "MS1 offset $v ppm"
bash "$H/variant.sh" offset "$1" 100000 0 10 "$2" "$3" "$v"
