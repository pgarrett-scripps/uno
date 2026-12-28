#!/bin/bash
# step 1: the first RT curve of the 21 saved anchor sets, today's and three variants (variants.md), 200 rt seeds each; tables in experiments/rt_curve/offline
# needs the example rt_curve_seeds, which exists at commit 3f4cfba only
set -euo pipefail; export PATH=$HOME/.cargo/bin:$PATH RAYON_NUM_THREADS=${AJS_CPU:-8}; cd "$(dirname "$(realpath "$0")")/../.."
D=$HOME/Repos/uno-next/experiments/seed_collapse; O=$HOME/Repos/uno-next/experiments/rt_curve/offline; mkdir -p "$O"; F=$HOME/Repos/uno-next/experiments/feature_cut
cargo build -q --release -p uno-ms-core --example rt_curve_seeds
for d in "$D"/q1.*; do n=$(basename "$d"); r=$(cut -d. -f2 <<< "$n"); [ -s "$O/$n.tsv" ] && continue
  case $r in 200pg) t=$F/harm/tables/base.koth.astral_200pg_rep1.tsv;; C0*) t=$F/pxd030780/search/t100/seed0/TechAE_$r.features.tsv;; *) t=$F/pxd030780/search/base/seed0/TechAE_$r.features.tsv;; esac
  read -r lo hi < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="rtApex")c=i;next}{v=$c+0;if(NR==2||v<a)a=v;if(NR==2||v>b)b=v}END{print a,b}' "$t")
  target/release/examples/rt_curve_seeds "$d"/diag/01.anchors.tsv "$d"/diag/02.curve.first.tsv "${n##*.}" 200 "$D/reference/$r.tsv" "$lo" "$hi" > "$O/$n.part"; mv "$O/$n.part" "$O/$n.tsv"; echo "$n ok, features $lo-$hi min"; done
