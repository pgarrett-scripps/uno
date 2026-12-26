#!/bin/bash
# queue H7: first curves exchanged between the search with and without the top 100k cut, same run and seed
set -euo pipefail; R=$(dirname "$(realpath "$0")")/run.sh; D=$HOME/Repos/uno-next/experiments/seed_collapse
for p in D01:0 A05:1 E04:2; do r=${p%:*}; s=${p#*:}
  for x in t100:q1 base:q4; do arm=${x%:*}; from=${x#*:}
    ajs submit --json --class background -c 8 -m 6500M -t 60m -p uno --meta est=7m -T "uno seed diagnosis: $r seed $s, $arm search with the curve of $from" -d "Question 4: does the cut let a search recover from a short RT curve" -- \
      env CAL="$(ls "$D/$from.$r.$s/diag/"*.curve.first.tsv | head -1)" "$R" "cross.$r.$s.$arm" "TechAE_$r" "$arm" "$s" "$s" "$s" "$s" | python3 -c "import json,sys;print(json.load(sys.stdin)['id'])"
  done; done
