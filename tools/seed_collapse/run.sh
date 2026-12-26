#!/bin/bash
# one diagnostic search: run.sh NAME RUN ARM DECOY RT CV CLASSIFIER   (seeds of the four random parts)
# results in experiments/seed_collapse/NAME; BIN and CAL (a first RT curve) can be set. Never overwrites.
set -euo pipefail; export UNO_RT_CACHE=0 UNO_IM_CACHE=0 RAYON_NUM_THREADS=${AJS_CPU:-8}
E=$HOME/Repos/uno-next/experiments; d=$E/seed_collapse/$1; H=$(dirname "$(realpath "$0")"); BIN=${BIN:-$E/seed_collapse/uno_diag}
[ -e "$d/ok" ] && { echo exists; exit 0; }
rm -rf "$d.part"; mkdir -p "$d.part/diag"
{ cat "$H/../instruments/profiles/bundled.toml"; printf 'decoy_seed = %s\n\n[scoring]\nseed = %s\nrt_seed = %s\ncv_seed = %s\nclassifier_seed = %s\n' "$4" "$4" "$5" "$6" "$7"; } > "$d.part/config.toml"
[ "${DIAG:-1}" = 1 ] && export UNO_DIAG_DIR=$d.part/diag
[ -n "${CAL:-}" ] && export UNO_DIAG_CAL=$CAL
/usr/bin/time -f "%e s, %M kB" -o "$d.part/time" "$BIN" --features "$E/feature_cut/pxd030780/search/$3/seed0/$2.features.tsv" --config "$d.part/config.toml" \
  --fasta "$E/instruments/entrapment.fasta" --out-proteins "$d.part/proteins.tsv" > "$d.part/log" 2>&1 || { tail -5 "$d.part/log"; exit 1; }
touch "$d.part/ok"; mv "$d.part" "$d"; cat "$d/time"; grep -E "proteins: [0-9]+ target" "$d/log" | cut -c28-
if [ "$4 $4 $4" = "$5 $6 $7" ] && [ -z "${CAL:-}" ]; then
  cmp "$d/proteins.tsv" "$E/feature_cut/pxd030780/search/$3/seed$4/$2.proteins.tsv" && echo "identical to the finished search" || { echo "DIFFERS from the finished search"; exit 1; }
fi
