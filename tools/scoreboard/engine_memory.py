#!/usr/bin/env python3
"""Peak memory and wall time of a k-pass run against one search, same binary.

  engine_memory.py K1_RUN K3_RUN EXPECTED

Fails unless EXPECTED searches are paired and every one peaks within 1.25x."""
import statistics as st
import sys

import consensus as C
import scoreboard as S

one, many, expected = sys.argv[1], sys.argv[2], int(sys.argv[3])
C.require_passes(S.RUNS / one, 1)
C.require_passes(S.RUNS / many, 3)
rows = []
for p in sorted((S.RUNS / many).glob("*.time")):
    q = S.RUNS / one / p.name
    if q.exists() and p.with_suffix(".tsv").exists():
        new, old = ([float(x) for x in f.read_text().split()[-4:]] for f in (p, q))
        rows.append((new[3] / old[3], new[0] / old[0], (new[1] + new[2]) / (old[1] + old[2]), p.stem))
mem = [r[0] for r in rows]
print(f"{len(rows)} pairs; peak memory median x{st.median(mem):.3f}, max x{max(mem):.3f} ({max(rows)[3]}); "
      f"wall median x{st.median(r[1] for r in rows):.2f}, CPU median x{st.median(r[2] for r in rows):.2f} (shared machine)")
ok = len(rows) == expected and max(mem) <= 1.25
print("PASS" if ok else "FAIL")
sys.exit(not ok)
