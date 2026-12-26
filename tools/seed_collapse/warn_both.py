#!/usr/bin/env python3
"""warn_both.py: description after q3_check.txt, no second check. The same flag on the uncut PXD030780 searches of the check, with bad = under half of
the best search of the run on EITHER table (no cut or top 100k), which also sees runs where every uncut seed did badly."""
import json

from warn import F, HERE, groups, numbers, rest

w = json.loads((HERE / "warn.json").read_text())
n = {"bad, flagged": [], "bad, not flagged": [], "good, flagged": [], "good, not flagged": []}
for name, run, bases, end in rest():
    if name == "PXD030780 base":
        best = max(groups(F / f"pxd030780/search/{a}/seed{s}/TechAE_{run}.proteins.tsv") for a in ("base", "t100") for s in range(3))
        for s, b in enumerate(bases):
            g, v = groups(f"{b}{end}"), numbers(f"{b}.log")[w["candidate"]]
            n[f"{'bad' if g < best / 2 else 'good'}, {'flagged' if v < w['threshold'] else 'not flagged'}"].append(f"{run} s{s} {g}/{best} ({v:.0f})")
for k, x in n.items():
    print(f"{k}: {len(x)}" + (": " + "; ".join(x) if k != "good, not flagged" else ""))
