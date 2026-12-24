#!/bin/bash
# One variant on one file: variant.sh VARIANT PICKER TOP MIN_ISOTOPES PPM SEED NAME [OFFSET] (table in variants.md)
set -euo pipefail; export UNO_RT_CACHE=0 UNO_IM_CACHE=0 RAYON_NUM_THREADS=${AJS_CPU:-4} POLARS_MAX_THREADS=4
O=$HOME/Repos/uno-next/experiments/instruments; H=$(dirname "$(realpath "$0")"); d=$O/search/$1/seed$6; n=$7; mkdir -p "$d"; [ -e "$d/$n.ok" ] && { echo "exists"; exit 0; }
uv run -q --no-project --with polars python "$H/cut_features.py" "$O/diag/features/$2/$n/features.tsv" "$d/$n.features.tsv" "$3" "$4" "${8:-0}"
{ cat "$H/profiles/bundled.toml"; printf '\n[matching]\nppm_tolerance = %s\n' "$5"; } > "$d/config.$n.toml"
"$O/uno" --features "$d/$n.features.tsv" --config "$d/config.$n.toml" --fasta "$O/entrapment.fasta" --seed "$6" --out-proteins "$d/$n.proteins.tsv" \
  --out-lfq "$d/$n.lfq.tsv" --out-peptide-scores "$d/$n.scores.tsv" > "$d/$n.log" 2>&1 || { tail -4 "$d/$n.log"; exit 1; }
gzip -f "$d/$n.scores.tsv"; touch "$d/$n.ok"; grep -E "proteins: |bootstrap:" "$d/$n.log" | tail -2 | cut -c28-240
