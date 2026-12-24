#!/bin/bash
# Centroided MS1 mzML of one development or held-out file: convert.sh PICKER FILE
# PICKER: local (local maximum, the converter's default) or cwt. Writes experiments/instruments/mzml/PICKER.
# SCIEX: pick each MS1 scan. Waters: lock mass correction (leucine enkephalin), no lock mass scans,
# drift bins summed to one profile scan, then picked. Zero-intensity points are removed.
set -euo pipefail
O=$HOME/Repos/uno-next/experiments/instruments; H=$(dirname "$(realpath "$0")"); R=$O/rawbridge/target/release/rawbridge
case $1 in local) pick="peakPicking true 1-";; cwt) pick="peakPicking cwt snr=0.1 peakSpace=0.01 msLevel=1-";; *) exit 2;; esac
[ "$(df --output=avail -BG "$O" | tail -1 | tr -dc 0-9)" -ge 60 ] || { echo "less than 60 GB free: stopped"; exit 1; }
name=$(basename "${2%.*}"); out=$O/mzml/$1; mkdir -p "$out" "$O/profile"; [ -e "$out/$name.mzML" ] && { echo "exists $name"; exit 0; }
in=$2
if [ -d "$2" ]; then
  in=$O/profile/$name.mzML
  [ -e "$in" ] || { $R convert "$2" --mzML --noindex -z --combineIonMobilitySpectra --ignoreCalibrationScans --filter "lockmassRefiner mz=556.2771 tol=0.5" \
    --filter "msLevel 1" -o - 2> "$O/profile/$name.log" | uv run -q --no-project --with numpy python "$H/sum_drift.py" > "$in.part"; mv "$in.part" "$in"; }
fi
$R convert "$in" --mzML -z --filter "msLevel 1" --filter "$pick" --filter "zeroSamples removeExtra" -o "$out" --outfile "$name.part" > "$out/$name.log" 2>&1
mv "$out/$name.part.mzML" "$out/$name.mzML"; ls -l "$out/$name.mzML"
uv run -q --no-project --with numpy python "$H/../matrix_diagnosis/check_mzml.py" "$out/$name.mzML" | head -20
