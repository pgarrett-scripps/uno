#!/usr/bin/env python3
"""first_curve.py [PREFIX [RUN ..]]: the first RT curve against the run's reference curve, as hypotheses.md H1 defines it.

Reference = the best stage of the best search of the run, for every search of that run, itself included (stages.py took the
best OTHER search, which leaves a bad one as the reference of A05 seed 0). Added after stages.py had been read: 'covered' = the
predicted RT between the curve's first and last knot, as a share of the anchors; outside it uno's curve is flat.
'usable' = share of the anchors where the first curve is within 3.5 min (the largest sigma) of the reference."""
import sys

import numpy as np
from stages import D, at, load


def main(prefix="q1", *runs):
    print("search: groups at own 1% | bootstrap proteins, anchors | first curve: distance to reference median, 90% (min); knots, predicted RT covered, observed minutes covered; covered; usable | proteins after stage 1 (sigma x1.0), best stage")
    for r in runs or ("D01", "A05", "E04", "B04"):
        got = {d.name: load(d) for d in sorted(D.glob(f"{prefix}.{r}.*")) if (d / "ok").exists()}
        best = max(got.values(), key=lambda s: s["n"])
        lo, hi = np.quantile(best["x"], [0.01, 0.99])
        print(f"  {r}: predicted RT of the anchors {lo:.1f} to {hi:.1f}; reference curve {at(best['cal'], lo):.0f} to {at(best['cal'], hi):.0f} min")
        for k, s in got.items():
            x, (kx, ky) = s["x"], s["first"]
            off = abs(at(s["first"], x) - at(best["cal"], x))
            one = next(n for t, _, n, _, _ in s["stages"] if t == "stage1.x1.00.floor0")
            print(f"  {k:9} {s['n']:5} | {len(s['boot']):4} {len(x):6} | {np.median(off):5.2f} {np.quantile(off, .9):5.1f}; {len(kx):3}, {kx[0]:.1f}-{kx[-1]:.1f}, {ky[0]:.0f}-{ky[-1]:.0f} min; "
                  f"{np.mean((x >= kx[0]) & (x <= kx[-1])):4.0%}; {np.mean(off <= 3.5):4.0%} | {one:4} {max(n for _, _, n, _, _ in s['stages']):5}")


if __name__ == "__main__":
    main(*sys.argv[1:])
