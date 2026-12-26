#!/usr/bin/env python3
"""cut.py: question 4 (H6): the same run and seed without a cut and with the top 100k. Reference for both = the best search of the run with the
cut (all three are good there); on the curve = within 2 min of it. early = first curve covers under 45% of the anchors, over 200 rt seeds."""
import re

import numpy as np
from stages import D, at, load

early = lambda f: np.mean([float(x.split("\t")[7]) < 0.45 for x in f.read_text().splitlines() if x.startswith("uno")])  # noqa: E731
print("run seed: no cut > top 100k | features | p of the bootstrap | bootstrap proteins | anchors | on the true curve: number, share | first curve covers | early | groups at own 1%")
total = {}
for r in ("D01", "A05", "E04"):
    s = {(k, i): load(D / f"{q}.{r}.{i}") for k, q in (("no", "q1"), ("cut", "q4")) for i in range(3)}
    ref = max((s["cut", i] for i in range(3)), key=lambda x: x["n"])["cal"]
    for i in range(3):
        row = []
        for k, q, d in (("no", "q1", "ransac"), ("cut", "q4", "ransac_cut")):
            x, log = s[k, i], (D / f"{q}.{r}.{i}/log").read_text()
            on = abs(x["y"] - at(ref, x["x"])) <= 2
            kx = x["first"][0]
            row.append([re.search(r"loaded (\d+) features", log)[1], float(re.search(r"mass-anchor bootstrap:.*?p=([\d.]+)", log)[1]), len(x["boot"]), len(on), on.sum(), on.mean(), np.mean((x["x"] >= kx[0]) & (x["x"] <= kx[-1])), early(D / f"{d}/{q}.{r}.{i}.tsv"), x["n"]])
            total.setdefault((r, k), []).append([float(v) for v in row[-1]])
        print(f"  {r} {i}: " + " | ".join(f"{a} > {b}" if j in (0, 2, 3, 4, 8) else f"{a:.3f} > {b:.3f}" if j == 1 else f"{a:.0%} > {b:.0%}" for j, (a, b) in enumerate(zip(*row))))
print("\nH6, medians of the three seeds:")
for r in ("D01", "A05", "E04"):
    a, b = (np.median(total[r, k], axis=0) for k in ("no", "cut"))
    print(f"  {r}: p {a[1]:.3f} > {b[1]:.3f} {'lower' if b[1] < a[1] else 'NOT lower'}; on-curve share {a[5]:.1%} > {b[5]:.1%} {'higher' if b[5] > a[5] else 'NOT higher'}; early {a[7]:.0%} > {b[7]:.0%} {'rarer' if b[7] < a[7] else 'NOT rarer'}")
