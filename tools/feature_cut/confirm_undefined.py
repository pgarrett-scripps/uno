#!/usr/bin/env python3
"""confirm_undefined.py: marks 1-3 of confirm.md where base has 0 groups in a seed, so t100 / base is undefined.

Written AFTER confirm.py judge had printed FAIL with every median undefined (confirm_result.txt). confirm.md does not say
what a ratio with base 0 is. Same searches, runs, seeds and bootstrap; only the undefined ratios are replaced, in every way
from the most favourable to t100 to the least: infinite (its limit when t100 > 0); left out (median of the other seeds, run
left out if none); 1 (no change); 0 (t100 lost everything, the lowest a ratio can be)."""
import evaluate as V
import numpy as np
from confirm import OUT, RUNS, SEEDS

d = {(a, s, r): V.load(OUT / f"search/{a}/seed{s}/{r}") for a in ("base", "t100") for s in SEEDS for r in RUNS}
rng = np.random.default_rng(1)
draws = np.concatenate([5 * g + rng.integers(0, 5, (10000, 5)) for g in range(5)], axis=1)
marks = {"own 1%": lambda x: x["n"], "depth 5%": lambda x: x["depth"]}
for a in ("base", "t100"):
    n = np.array([[d[a, s, r]["n"] for s in SEEDS] for r in RUNS])
    print(f"{a}: own-1% groups over 75 searches: {(n == 0).sum()} with 0, {(n < 1000).sum()} under 1,000, median {np.median(n):.0f}; "
          f"runs with a 0: {', '.join(r for r, v in zip(RUNS, n) if (v == 0).any()) or 'none'}")
for k, get in marks.items():
    b, t = (np.array([[get(d[a, s, r]) for s in SEEDS] for r in RUNS], float) for a in ("base", "t100"))
    print(f"\n{k}: median over runs of t100 / base (95% interval)")
    for name, fill in (("infinite", np.inf), ("left out", np.nan), ("1", 1.0), ("0", 0.0)):
        q = np.where(b > 0, t / np.where(b > 0, b, 1), fill)
        with np.errstate(all="ignore"):
            v = np.array([np.median(x[~np.isnan(x)]) if (~np.isnan(x)).any() else np.nan for x in q])
            boot = np.nanmedian(v[draws], axis=1)
        lo, hi = np.quantile(boot, [0.025, 0.975], method="lower")
        print(f"  undefined = {name:9} {np.nanmedian(v):.3f} ({lo:.3f}-{hi:.3f}), lowest run {np.nanmin(v):.3f}, runs above 1: {(v > 1).sum()} of {(~np.isnan(v)).sum()}")
    whole = [i for i in range(25) if (b[i] > 0).all()]
    print(f"  only the {len(whole)} runs without a 0: {np.median([np.median(t[i] / b[i]) for i in whole]):.3f}")
b, t = (np.array([d[a, s, r]["n"] for r in RUNS for s in SEEDS], float) for a in ("base", "t100"))
b5, t5 = (np.array([d[a, s, r]["depth"] for r in RUNS for s in SEEDS], float) for a in ("base", "t100"))
print("\nby base's own-1% groups in the same search (description, no mark): searches, median t100 / base own 1%, depth at 5%")
for lo, hi in ((1, 1000), (1000, 2000), (2000, 9999)):
    k = (b >= lo) & (b < hi)
    print(f"  base {lo}-{hi - 1}: {k.sum()}, {np.median(t[k] / b[k]):.3f}, {np.median(t5[k] / b5[k]):.3f}")
