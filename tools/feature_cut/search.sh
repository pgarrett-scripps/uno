#!/bin/bash
# one arm on one run: search.sh ARM SEED NAME (experiments/feature_cut/search/ARM/seedSEED/NAME.*); never overwrites
set -euo pipefail; export UNO_RT_CACHE=0 UNO_IM_CACHE=0 RAYON_NUM_THREADS=${AJS_CPU:-4} POLARS_MAX_THREADS=4
E=$HOME/Repos/uno-next/experiments; O=$E/instruments; H=$(dirname "$(realpath "$0")"); d=$E/feature_cut/search/$1/seed$2; n=$3; mkdir -p "$d"
[ -e "$d/$n.ok" ] && { echo "exists"; exit 0; }
uv run -q --no-project --with polars python "$H/cut.py" "$1" "$O/diag/features/orbitrap/$n/features.tsv" "$d/$n.features.tsv"
/usr/bin/time -f "%e s, %M kB" -o "$d/$n.time" "$O/uno" --features "$d/$n.features.tsv" --config "$H/../instruments/profiles/bundled.toml" --fasta "$O/entrapment.fasta" \
  --seed "$2" --out-proteins "$d/$n.proteins.tsv" --out-lfq "$d/$n.lfq.tsv" --out-peptide-scores "$d/$n.scores.tsv" > "$d/$n.log" 2>&1 || { tail -4 "$d/$n.log"; exit 1; }
gzip -f "$d/$n.scores.tsv"; touch "$d/$n.ok"; cat "$d/$n.time"; grep -E "loaded|proteins: " "$d/$n.log" | tail -2 | cut -c28-200
