#!/bin/bash
# queue question 2: swaps.sh   (8 swaps and 2 curve replacements per pair)
set -euo pipefail; R=$(dirname "$(realpath "$0")")/run.sh; D=$HOME/Repos/uno-next/experiments/seed_collapse
q(){ ajs submit --json --class background -c 8 -m 6500M -t 60m -p uno --meta est=8m -T "uno seed diagnosis, swap: $1" -d "Question 2: which random part makes a search collapse" -- "${@:2}" | python3 -c "import json,sys;print(json.load(sys.stdin)['id'])"; }
curve(){ ls "$D/q1.$1.$2/diag/"*.curve.first.tsv | head -1; }
for p in D01:0:2 A05:1:0 E04:2:0; do IFS=: read -r r b g <<< "$p"
  for pair in "$b $g" "$g $b"; do set -- $pair
    q "$r seed $1, decoys of $2" "$R" "swap.$r.$1.decoy$2" "TechAE_$r" base "$2" "$1" "$1" "$1"
    q "$r seed $1, RT fit of $2" "$R" "swap.$r.$1.rt$2" "TechAE_$r" base "$1" "$2" "$1" "$1"
    q "$r seed $1, folds of $2" "$R" "swap.$r.$1.cv$2" "TechAE_$r" base "$1" "$1" "$2" "$1"
    q "$r seed $1, classifier of $2" "$R" "swap.$r.$1.clf$2" "TechAE_$r" base "$1" "$1" "$1" "$2"
    q "$r seed $1, first RT curve of $2" env CAL="$(curve "$r" "$2")" "$R" "swap.$r.$1.curve$2" "TechAE_$r" base "$1" "$1" "$1" "$1"
  done
done
