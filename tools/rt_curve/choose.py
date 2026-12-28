#!/usr/bin/env python3
"""choose.py: step 1, the rule of variants.md on experiments/rt_curve/offline (21 anchor sets, 200 rt seeds)"""
from collections import Counter
from pathlib import Path

import numpy as np

D = Path.home() / "Repos/uno-next/experiments/rt_curve/offline"
NAMES = ("today", "all", "last", "support")
files = sorted(D.glob("q1.*.tsv"))
assert len(files) == 21, len(files)
wins, total = Counter(), {}
print("anchor set | variant: distance to the reference, median and worst tenth (min), median over 200 rt seeds [95% of the seeds, worst tenth]; coverage; pairs kept")
for f in files:
    rows = [x.split("\t") for x in f.read_text().splitlines()]
    got = {}
    for n in NAMES:
        v = np.array([[float(c) for c in x[2:]] for x in rows if x[0] == n])
        assert len(v) == 200, (f, n, len(v))
        got[n] = (np.median(v[:, 5]), np.median(v[:, 4]), np.median(v[:, 3]), np.quantile(v[:, 5], .95), np.median(v[:, 0]))
        total.setdefault(n, []).append(got[n])
    best = min(NAMES[1:], key=lambda n: (round(got[n][0], 3), round(got[n][1], 3), -got[n][2]))
    wins[best] += 1
    print(f"  {f.stem:9} " + " | ".join(f"{n} {g[1]:.2f} {g[0]:5.1f} [{g[3]:5.1f}] {g[2]:4.0%} {g[4]:4.0f}" for n, g in got.items()) + f" | {best}")
print("\nmedian over the 21 sets: distance median, worst tenth, coverage; sets where it is the best new variant; sets with a lower worst tenth than today")
for n in NAMES:
    v = np.array(total[n])
    print(f"  {n:8} {np.median(v[:, 1]):.2f} {np.median(v[:, 0]):5.1f} {np.median(v[:, 2]):4.0%}  {wins[n]:2}  {np.sum(v[:, 0] < np.array(total['today'])[:, 0]):2}")
print("\nCHOSEN:", wins.most_common(1)[0][0])
