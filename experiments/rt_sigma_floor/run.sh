#!/bin/bash
# usage: run.sh ARM SEED hela|astral   (resumable; one output set per search)
# Same inputs, argv and environment as uno-paper biosaur2_controls_20260919 execution.json.
set -u
H=$(cd "$(dirname "$0")" && pwd); R=$HOME/Repos/uno-paper/benchmark/results
I=$R/koth_refresh_20260918/inputs; F=$R/biosaur2_controls_20260919/features
arm=$1 seed=$2
unset UNO_RT_FLOOR_EST UNO_RT_FLOOR_ML
case $arm in
  base) ;;
  abs005) export UNO_RT_FLOOR_EST=0.05 UNO_RT_FLOOR_ML=0.05 ;;
  span2) export UNO_RT_FLOOR_EST=span:0.02 UNO_RT_FLOOR_ML=span:0.02 ;;
  *) echo "unknown arm $arm"; exit 2 ;;
esac
case $3 in
  hela) files="hela5min_09734 hela5min_09746 hela5min_09766 hela5min_09778 hela5min_09950 faims_LUM2_05433_VG" ;;
  astral) files=$(for a in 100ng_rep2 100ng_rep3 100ng_rep4 10ng_rep1 10ng_rep4 10ng_rep6 1ng_rep1 1ng_rep2 1ng_rep4 200pg_rep1 200pg_rep2 200pg_rep3; do echo astral_$a; done) ;;
  *) echo "unknown set $3"; exit 2 ;;
esac
export RAYON_NUM_THREADS=8 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 UNO_RT_CACHE=0 UNO_IM_CACHE=0
export RUST_LOG=info,uno_core::score=debug
rc=0
for f in $files; do
  o=$H/out/$arm.$f.$seed; [ -s "$o.tsv" ] && continue
  if "$H/out/uno" --features "$F/$f.features.tsv" --fasta "$I/primary.fasta" --config "$I/primary.toml" \
      --rt-model "$I/rt.urtc" --seed "$seed" --out-proteins "$o.part" >"$o.log" 2>&1
  then mv "$o.part" "$o.tsv"; echo "ok $o"; else echo "FAIL $o"; rc=1; fi
done
exit $rc
