#!/bin/bash
# MS1 mzML of one development or held-out file: convert.sh PICKER FILE
# PICKER: local (local maximum, the converter's default) or cwt: both report the highest sample;
#   gaussian, segment: rawbridge's pickers under test (sageplus's build a0fbbcfe), settings of its benchmark;
#   profile: not picked, koth's own quadratic fit runs in uno. Writes experiments/instruments/mzml/PICKER.
# Every picker starts from the same profile file. Waters: lock mass correction (leucine enkephalin), no lock
# mass scans, drift bins summed to one scan. Zero-intensity points are removed after picking.
set -euo pipefail
O=$HOME/Repos/uno-next/experiments/instruments; H=$(dirname "$(realpath "$0")"); R="$O/rawbridge/target/release/rawbridge convert"; X=$R
case $1 in local) pick="peakPicking true 1-";; cwt) pick="peakPicking cwt snr=0.1 peakSpace=0.01 msLevel=1-";;
  gaussian) X=$O/msconvert-segment-a0fbbcfe; pick="peakPicking gaussian snr=0 valley=1 intensity=apex msLevel=1-";;
  segment) X=$O/msconvert-segment-a0fbbcfe; pick="peakPicking segment merge=0.5 snr=0 minSamples=1 intensity=apex msLevel=1-";;
  profile) pick="";; *) exit 2;; esac
[ "$(df --output=avail -BG "$O" | tail -1 | tr -dc 0-9)" -ge 60 ] || { echo "less than 60 GB free: stopped"; exit 1; }
name=$(basename "${2%.*}"); out=$O/mzml/$1; mkdir -p "$out" "$O/profile"; [ -e "$out/$name.mzML" ] && { echo "exists $name"; exit 0; }
in=$O/profile/$name.mzML
if [ ! -e "$in" ]; then
  if [ -d "$2" ]; then
    $R "$2" --mzML --noindex -z --combineIonMobilitySpectra --ignoreCalibrationScans --filter "lockmassRefiner mz=556.2771 tol=0.5" \
      --filter "msLevel 1" -o - 2> "$O/profile/$name.log" | uv run -q --no-project --with numpy python "$H/sum_drift.py" > "$in.part"
  else $R "$2" --mzML --noindex -z --filter "msLevel 1" -o - 2> "$O/profile/$name.log" > "$in.part"; fi
  mv "$in.part" "$in"
fi
if [ -z "$pick" ]; then ln "$in" "$out/$name.mzML"; else
  $X "$in" --mzML -z --filter "$pick" --filter "zeroSamples removeExtra" -o "$out" --outfile "$name.part" > "$out/$name.log" 2>&1
  mv "$out/$name.part.mzML" "$out/$name.mzML"; fi
ls -l "$out/$name.mzML"
uv run -q --no-project --with numpy python "$H/check_ms1.py" "$out/$name.mzML"
