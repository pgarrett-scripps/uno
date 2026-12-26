#!/bin/bash
# queue the swaps of H5: first RT curve and rt seed, both ways, in C02, C04 (top 100k) and koth 200pg_rep1 (12 searches)
set -euo pipefail; R=$(dirname "$(realpath "$0")")/run.sh; D=$HOME/Repos/uno-next/experiments/seed_collapse
q(){ ajs submit --json --class background -c 8 -m 6G -t 60m -p uno --meta est=6m -T "uno seed diagnosis, swap: $1" -d "Question 2 in the other known cases" -- "${@:2}" | python3 -c "import json,sys;print(json.load(sys.stdin)['id'])"; }
for p in C02:1:2:TechAE_C02:t100 C04:1:0:TechAE_C04:t100 200pg:0:1:astral_200pg_rep1:koth; do IFS=: read -r r b g name arm <<< "$p"
  for pair in "$b $g" "$g $b"; do set -- $pair
    q "$r seed $1, RT fit of $2" "$R" "swap.$r.$1.rt$2" "$name" "$arm" "$1" "$2" "$1" "$1"
    q "$r seed $1, first RT curve of $2" env CAL="$(ls "$D/q1.$r.$2/diag/"*.curve.first.tsv | head -1)" "$R" "swap.$r.$1.curve$2" "$name" "$arm" "$1" "$1" "$1" "$1"
  done
done
