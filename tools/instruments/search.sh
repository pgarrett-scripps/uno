#!/bin/bash
# One search: search.sh PROFILE SEED MZML. PROFILE is profiles/PROFILE.toml (bundled = uno's defaults with the
# benchmark digest). Writes experiments/instruments/search/PROFILE/seedSEED/NAME.*; never overwrites.
set -euo pipefail; export UNO_RT_CACHE=0 UNO_IM_CACHE=0 RAYON_NUM_THREADS=${AJS_CPU:-4}
O=$HOME/Repos/uno-next/experiments/instruments; H=$(dirname "$(realpath "$0")"); name=$(basename "$3" .mzML); d=$O/search/$1/seed$2; mkdir -p "$d"
[ -e "$d/$name.ok" ] && { echo "exists $name"; exit 0; }
"$O/uno" --raw "$3" --config "$H/profiles/$1.toml" --fasta "$O/entrapment.fasta" --seed "$2" --out-proteins "$d/$name.proteins.tsv" \
  --out-lfq "$d/$name.lfq.tsv" --out-peptides "$d/$name.peptides.tsv" --out-peptide-scores "$d/$name.scores.tsv" > "$d/$name.log" 2>&1 & pid=$!
# resident memory every 2 s beside the log's time stamps, to see which stage needs it
while kill -0 $pid 2>/dev/null; do echo "$(date -u +%H:%M:%S) $(awk '/VmRSS|VmHWM/ {printf "%.2f ", $2 / 1048576}' /proc/$pid/status 2>/dev/null)"; sleep 2; done > "$d/$name.memory" || true
wait $pid || { tail -4 "$d/$name.log"; tail -n 1 "$d/$name.memory"; exit 1; }
gzip -f "$d/$name.peptides.tsv" "$d/$name.scores.tsv"; touch "$d/$name.ok"; grep -E "loaded .* features|proteins:|sigma|shift" "$d/$name.log" | tail -8
