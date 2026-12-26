#!/usr/bin/env python3
"""ransac.py: the first RT curve of each saved anchor set over 200 rt seeds (H4). 'early' = the curve covers under 45% of the anchors,
a line between the bad (19-35%) and good (50-75%) curves of A05 and E04; D01 seed 0 (50%) shows that it is no sharp line."""
import sys
from pathlib import Path

import numpy as np

D = Path.home() / "Repos/uno-next/experiments/seed_collapse" / (sys.argv[1] if sys.argv[1:] else "ransac")
print("anchor set (decoy seed) | uno: covered 5, 25, 50, 75, 95%; early; kept median (range) | last observed minute 5, 50, 95% || without narrowing: covered 5, 50, 95%; early; last minute 50%\n    distance to the reference curve, median over the anchors / 90%: uno, 5, 50, 95% of the seeds || without narrowing")
for f in sorted(D.glob("*.tsv")):
    r = [x.split("\t") for x in f.read_text().splitlines()]
    v = {k: np.array([[float(c) for c in x[1:]] for x in r if x[0] == k]) for k in ("uno", "wide")}
    q = lambda a, *p: " ".join(f"{x:.0%}" for x in np.quantile(a, p))  # noqa: E731
    u, w = v["uno"], v["wide"]
    print(f"  {f.stem:9} | {q(u[:, 6], .05, .25, .5, .75, .95)}; {np.mean(u[:, 6] < .45):4.0%}; {np.median(u[:, 1]):.0f} ({u[:, 1].min():.0f}-{u[:, 1].max():.0f}) | " + " ".join(f"{x:.0f}" for x in np.quantile(u[:, 5], (.05, .5, .95))) +
          f" || {q(w[:, 6], .05, .5, .95)}; {np.mean(w[:, 6] < .45):4.0%}; {np.median(w[:, 5]):.0f}")
    d = lambda a: " ".join(f"{x:.1f}/{y:.1f}" for x, y in zip(np.quantile(a[:, 7], (.05, .5, .95)), np.quantile(a[:, 8], (.05, .5, .95))))  # noqa: E731
    print(f"            distance {d(u)} || {d(w)}")
