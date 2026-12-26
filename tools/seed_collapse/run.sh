#!/bin/bash
# one diagnostic search: run.sh NAME RUN ARM DECOY RT CV CLASSIFIER   (seeds of the four random parts)
# results in experiments/seed_collapse/NAME; BIN and CAL (a first RT curve) can be set. Never overwrites.
set -euo pipefail; export UNO_RT_CACHE=0 UNO_IM_CACHE=0 RAYON_NUM_THREADS=${AJS_CPU:-8}
E=$HOME/Repos/uno-next/experiments; d=$E/seed_collapse/$1; H=$(dirname "$(realpath "$0")"); BIN=${BIN:-$E/seed_collapse/uno_diag}
[ -e "$d/ok" ] && { echo exists; exit 0; }
rm -rf "$d.part"; mkdir -p "$d.part/diag"
{ cat "$H/../instruments/profiles/bundled.toml"; printf 'decoy_seed = %s\n\n[scoring]\nseed = %s\nrt_seed = %s\ncv_seed = %s\nclassifier_seed = %s\n' "$4" "$4" "$5" "$6" "$7"; } > "$d.part/config.toml"
X=$E/feature_cut/pxd030780/search/$3/seed0/$2.features.tsv; F=$E/instruments/entrapment.fasta; MODEL=(); OLD=$E/feature_cut/pxd030780/search/$3/seed$4/$2.proteins.tsv
if [[ $2 == astral_* ]]; then  # short run of the harm check: its table, FASTA, RT model and config; ARM = koth or biosaur2
  X=$E/feature_cut/harm/tables/base.$3.$2.tsv; OLD=$E/feature_cut/harm/search/base.$3.$2.$4.tsv; I=$HOME/Repos/uno-paper/benchmark/results/koth_refresh_20260918/inputs
  F=$I/primary.fasta; MODEL=(--rt-model "$I/rt.urtc"); cp "$I/primary.toml" "$d.part/primary.toml"
  python3 - "$I/primary.toml" "$d.part/config.toml" "${@:4}" <<'P'
import sys, tomllib
from pathlib import Path
src, out, *seeds = sys.argv[1:]
c = tomllib.loads(Path(src).read_text())
c.setdefault("digest", {})["decoy_seed"] = int(seeds[0])
c.setdefault("scoring", {}).update(zip(("seed", "rt_seed", "cv_seed", "classifier_seed"), map(int, (seeds[0], *seeds[1:]))))
v = lambda x: str(x).lower() if isinstance(x, bool) else repr(x).replace("'", '"')
Path(out).write_text("".join(f"{k} = {v(x)}\n" for k, x in c.items() if not isinstance(x, dict)) + "".join(f"[{t}]\n" + "".join(f"{k} = {v(x)}\n" for k, x in b.items()) for t, b in c.items() if isinstance(b, dict)))
P
fi
[ "${DIAG:-1}" = 1 ] && export UNO_DIAG_DIR=$d.part/diag
[ -n "${CAL:-}" ] && export UNO_DIAG_CAL=$CAL
/usr/bin/time -f "%e s, %M kB" -o "$d.part/time" "$BIN" --features "$X" "${MODEL[@]}" --config "$d.part/config.toml" \
  --fasta "$F" --out-proteins "$d.part/proteins.tsv" > "$d.part/log" 2>&1 || { tail -5 "$d.part/log"; exit 1; }
touch "$d.part/ok"; mv "$d.part" "$d"; cat "$d/time"; grep -E "proteins: [0-9]+ target" "$d/log" | cut -c28-
if [ "$4 $4 $4" = "$5 $6 $7" ] && [ -z "${CAL:-}" ]; then
  cmp "$d/proteins.tsv" "$OLD" && echo "identical to the finished search" || { echo "DIFFERS from the finished search"; exit 1; }
fi
