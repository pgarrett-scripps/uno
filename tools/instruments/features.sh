#!/bin/bash
# koth features with uno's bundled koth config: features.sh PICKER NAME (from mzml/PICKER/NAME.mzML)
set -euo pipefail; O=$HOME/Repos/uno-next/experiments/instruments; C=$(dirname "$(realpath "$0")")/../../crates/uno/src/koth_default.toml
d=$O/diag/features/$1; mkdir -p "$d"; [ -e "$d/$2/report.json" ] && { echo "exists $1 $2"; exit 0; }
"$O/koth_ff" "$O/mzml/$1/$2.mzML" --config "$C" --output "$d" --threads 8 > "$d/$2.log" 2>&1 || { tail -5 "$d/$2.log"; exit 1; }
grep -oE "Wrote [0-9]+ features" "$d/$2.log" || true
