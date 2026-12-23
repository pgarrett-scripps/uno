#!/bin/bash
# raw -> mzML -> damage check -> biosaur2 features, as for the 12 Astral development files
# (ThermoRawFileParser 1.4.5, biosaur2 0.2.28 defaults). No uno. Writes only under experiments/test_d.
#   prepare_test_d.sh STEM ..        STEM: CW0710_OldFAIMS_..  (500 pg is refused)
set -u; T=$(cd "$(dirname "$0")/.." && pwd); D=$T/../experiments/test_d; D=$(realpath "$D"); rc=0
IMG=quay.io/biocontainers/thermorawfileparser:1.4.5--ha8f3691_0
for b in "$@"; do
  case $b in *_500pg_*) echo "REFUSED $b"; exit 1;; esac
  if [ ! -s "$D/mzML/$b.mzML" ]; then
    # The disk is shared: never start a conversion that could leave under 50 GB free.
    free=$(df -BG --output=avail "$D" | tail -1 | tr -dc 0-9)
    [ "$free" -ge 54 ] || { echo "FAIL disk: only $free GB free, $b not converted"; exit 1; }
    t=$(mktemp -d "$D/tmp.XXXX")
    docker run --rm --network none --user "$(id -u):$(id -g)" -v "$HOME/Data/PXD066701_Astral/raw":/in:ro -v "$t":/out $IMG \
      ThermoRawFileParser -i "/in/$b.raw" -o /out -f 2 > "$D/logs/$b.convert.log" 2>&1 \
      && grep -q "Processing completed 0 errors, 0 warnings" "$D/logs/$b.convert.log" \
      && mv "$t/$b.mzML" "$D/mzML/" || { echo "FAIL convert $b"; rc=1; continue; }
    rmdir "$t"
  fi
  if [ ! -s "$D/logs/$b.check" ]; then
    python3 "$T/matrix_diagnosis/check_mzml.py" "$D/mzML/$b.mzML" > "$D/logs/$b.check.part"; ok=$?
    mv "$D/logs/$b.check.part" "$D/logs/$b.$([ $ok = 0 ] && echo check || echo DAMAGED)"
    [ $ok = 0 ] || { echo "DAMAGED $b"; cat "$D/logs/$b.DAMAGED"; continue; }
  fi
  if [ ! -s "$D/features/$b.features.tsv" ]; then
    biosaur2 "$D/mzML/$b.mzML" -o "$D/features/$b.part" > "$D/logs/$b.biosaur2.log" 2>&1 \
      && mv "$D/features/$b.part" "$D/features/$b.features.tsv" || { echo "FAIL biosaur2 $b"; rc=1; continue; }
  fi
  echo "ok $b"
done; exit $rc
