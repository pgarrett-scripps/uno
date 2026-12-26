#!/usr/bin/env python3
"""swaps.py: question 2 (H2, H3 of hypotheses.md): one part exchanged at a time. Flip = the search changes side of half of the run's best seed."""
import sys

from first_curve import np
from stages import D, load

PAIRS = {"D01": (0, 2), "A05": (1, 0), "E04": (2, 0)}
if sys.argv[1:] == ["other"]:  # H5
    PAIRS = {"C02": (1, 2), "C04": (1, 0), "200pg": (0, 1)}
PARTS = ("rt", "curve") if sys.argv[1:] else ("decoy", "rt", "cv", "clf", "curve")
flips = {}
for r, (b, g) in PAIRS.items():
    own = {s: load(D / f"q1.{r}.{s}") for s in (0, 1, 2)}
    half = max(s["n"] for s in own.values()) / 2
    print(f"{r}: bad seed {b} {own[b]['n']}, good seed {g} {own[g]['n']}, line {half:.0f}")
    for part in PARTS:
        line = []
        for s, o in ((b, g), (g, b)):
            d = D / f"swap.{r}.{s}.{part}{o}"
            if not (d / "ok").exists():
                line.append("missing")
                continue
            x = load(d)
            k, y = x["first"]
            flip = (x["n"] >= half) != (own[s]["n"] >= half)
            flips.setdefault(part, {})[r, s == b] = flip
            cover = "" if part == "curve" else f", first curve covers {np.mean((x['x'] >= k[0]) & (x['x'] <= k[-1])):.0%}, to {y[-1]:.0f} min"
            line.append(f"{x['n']:5}{' FLIP' if flip else '     '}{cover}")
        print(f"  {part:6} from the other: bad becomes {line[0]:55} | good becomes {line[1]}")
print()
for p, f in flips.items():
    both = [r for r in PAIRS if f.get((r, True)) and f.get((r, False))]
    print(f"{p:6} flips bad to good in {sum(v for (r, b), v in f.items() if b)} of 3, good to bad in {sum(v for (r, b), v in f.items() if not b)} of 3; both ways in {', '.join(both) or 'none'} -> {'CAUSE' if len(both) >= 2 else 'not shown'}")
