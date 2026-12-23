#!/bin/bash
# Opens Test D (17 Astral files), once. Design: notes/2026-12-23-consensus-astral-test.md.
# Four searches first (k = 1 and 3, both arms); the rest only if their manifests show 1 and 3 passes.
set -euo pipefail
cd "$(dirname "$0")"; X=$(realpath ../../experiments)
export UNO_SCOREBOARD_DIR=$X/test_d_board PYTHONDONTWRITEBYTECODE=1
BIN=$X/bin/uno_consensus K3=$X/scoreboard/consensus_k3.toml FIRST=$(python3 -c "import scoreboard as S; print(S.inputs()[\"files\"][0][\"dataset\"])")
[ -z "$(ls -A "$UNO_SCOREBOARD_DIR/runs")" ] || { echo "Test D was already opened"; exit 1; }
sha256sum "$BIN" | grep -q ^90c388c1 || { echo "wrong binary"; exit 1; }
python3 - "$K3" <<'P'
import sys, tomllib, scoreboard as S
n = [tomllib.load(open(p, "rb")).get("scoring", {}).get("consensus_passes", 1) for p in (S.inputs()["config"], sys.argv[1])]
sys.exit(f"configs give {n} passes, expected [1, 3]" if n != [1, 3] else 0)
P
submit() { python3 scoreboard.py submit "$@" --binary "$BIN" --why "Test D: held-out check of the frozen seed consensus" | awk '{print $1}'; }
passes() { python3 -c 'import sys, consensus as C, scoreboard as S
for n, k in (("test_d_k1", 1), ("test_d_k3", 3)): C.require_passes(S.RUNS / n, k, int(sys.argv[1]))' "$1"; }
wait_all() { ajs wait "$@" | grep -v ^done || true; }
ids="$(submit test_d_k1 --seeds 0 --per-job 1 --datasets $FIRST) $(submit test_d_k3 --config "$K3" --seeds 0 --per-job 1 --datasets $FIRST)"
wait_all $ids
passes 2; echo "first four searches show 1 and 3 passes"
ids="$(submit test_d_k1 --seeds 0 1 2) $(submit test_d_k3 --config "$K3" --seeds 0 1 2 --per-job 1)"
wait_all $ids
passes $((6 * $(python3 -c "import scoreboard as S; print(len(S.inputs()[\"files\"]))")))
python3 test_d.py test_d_k1 test_d_k3 --seeds 0 1 2 | tee "$X/test_d_board/verdict.txt"
