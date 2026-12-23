#!/usr/bin/env python3
"""Check that uno's own consensus equals the offline one from separate searches.

  verify_engine.py ENGINE_RUN SEARCH_RUN SEARCH_RUN ...   (names under runs/, pass order)

Compares every target's score (as printed, 3 decimals) and q-value (5 decimals).
Stops unless the engine manifests report as many passes as there are searches."""
import sys

import consensus as C
import scoreboard as S

engine, *searches = sys.argv[1:]
C.require_passes(S.RUNS / engine, len(searches))
files = bad = 0
for p in sorted((S.RUNS / engine).glob("*.tsv")):
    parts = [S.RUNS / n / p.name for n in searches]
    if not all(x.exists() for x in parts):
        print("no separate searches for", p.name)
        bad += 1
        continue
    want = {a: (f"{s:.3f}", f"{q:.5f}") for a, s, q in C.mean_design([C.load(x) for x in parts])}
    got = {a: (f"{s:.3f}", f"{q:.5f}") for a, d, s, q in C.load(p) if not d}
    diff = [a for a in want.keys() | got.keys() if want.get(a) != got.get(a)]
    files += 1
    bad += bool(diff)
    print("same" if not diff else f"DIFFERENT ({len(diff)} proteins, e.g. {diff[0]} "
          f"offline {want.get(diff[0])} engine {got.get(diff[0])})", p.name, len(want), "targets")
print(f"{files} files compared, {bad} problems")
sys.exit(bool(bad) or not files)
