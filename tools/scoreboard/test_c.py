#!/usr/bin/env python3
"""Check 2: judge the frozen seed consensus on held-out files. Written before opening.

  test_c.py K1_RUN K3_RUN --seeds 0 1 2 --low 1ng 5ng 10ng [--exclude DATASET ..]

A unit is one file in one arm. Its value is the median over seeds, k = 3 over k = 1. A
condition (`load` in inputs.json) is its median unit, and the statistic is the median
condition. Intervals resample conditions.
  a  own-1% human list: 95% lower end above 1
  b  ranking depth at 5%: same
  c  own-1% yeast/human pooled over everything: at most 1.10 times k = 1
  d  --low conditions pooled over arms and seeds: own-1% entrapment estimate at most 1.0%
Conditions with k = 1 median 5% depth under 100 leave a and b only. Fewer than four left
is inconclusive. Every search must be present, with
1 and 3 passes in its manifest."""
import argparse
import random
import statistics as st
import sys

import consensus as C
import scoreboard as S

p = argparse.ArgumentParser()
p.add_argument("one")
p.add_argument("many")
p.add_argument("--seeds", nargs="+", type=int, required=True)
p.add_argument("--low", nargs="+", required=True)
p.add_argument("--exclude", nargs="+", default=[], help="datasets to leave out (damaged input)")
a = p.parse_args()
inp = S.inputs()
scale = inp["n_human"] / inp["n_yeast"]
load = {f["dataset"]: f["load"] for f in inp["files"]}
if set(a.exclude) - set(load):
    sys.exit(f"--exclude names unknown datasets: {set(a.exclude) - set(load)}")
load = {d: c for d, c in load.items() if d not in a.exclude}
print(f"{len(load)} files" + (f", without {', '.join(a.exclude)}" if a.exclude else ""))
conds = list(dict.fromkeys(load.values()))
for n, k in ((a.one, 1), (a.many, 3)):
    C.require_passes(S.RUNS / n, k)
runs = {n: S.load(n, inp) for n in (a.one, a.many)}
want = {(arm, d, s) for arm in S.ARMS for d in load for s in a.seeds}
for n, r in runs.items():
    if want - set(r):
        sys.exit(f"{n}: {len(want - set(r))} of {len(want)} searches missing")
    runs[n] = {k: r[k] for k in want}


def unit(n, arm, d, key):
    return st.median(runs[n][arm, d, s][key] for s in a.seeds)


def pooled(n, cs, arms=S.ARMS):
    v = [r for (arm, d, _), r in runs[n].items() if load[d] in cs and arm in arms]
    return sum(r["h"] for r in v), sum(r["y"] for r in v)


def ratio(cond, key):
    return st.median(unit(a.many, arm, d, key) / max(1, unit(a.one, arm, d, key))
                     for arm in S.ARMS for d in load if load[d] == cond)


def fold(cs):
    (h1, y1), (h3, y3) = pooled(a.one, cs), pooled(a.many, cs)
    return (y3 / h3) / (y1 / h1) if y1 and h1 and h3 else float("nan")


def interval(cs, f):
    rng = random.Random(0)
    v = sorted(f(rng.choices(cs, k=len(cs))) for _ in range(4000))
    return v[100], v[3899]


def pooled_list(n, cs):  # resampled conditions count as often as they are drawn
    parts = [pooled(n, {c}) for c in cs]
    return sum(h for h, _ in parts), sum(y for _, y in parts)


base5 = {c: st.median(unit(a.one, arm, d, "d5") for arm in S.ARMS for d in load if load[d] == c) for c in conds}
kept = [c for c in conds if base5[c] >= 100]
table = {k: {c: ratio(c, k) for c in conds} for k in ("h", "d5", "d1")}
print("condition | k=1 5% depth | own-1% list x | 5% depth x | 1% depth x | own-1% human, yeast k=1 > k=3 | estimate k=1 > k=3")
for c in conds:
    o, m = pooled(a.one, {c}), pooled(a.many, {c})
    print(f"{c}{'' if c in kept else ' (not in a, b)'} | {base5[c]:.0f} | {table['h'][c]:.3f} | {table['d5'][c]:.3f} | "
          f"{table['d1'][c]:.3f} | {o[0]}, {o[1]} > {m[0]}, {m[1]} | {C.estimate(*o, scale):.2%} > {C.estimate(*m, scale):.2%}")
for arm in S.ARMS:
    o, m = pooled(a.one, conds, (arm,)), pooled(a.many, conds, (arm,))
    print(f"{arm}: own-1% {o[0]}, {o[1]} > {m[0]}, {m[1]}; estimate {C.estimate(*o, scale):.2%} > {C.estimate(*m, scale):.2%}")

marks = {}
if kept:
    for mark, key in (("a", "h"), ("b", "d5")):
        def f(cs, key=key):
            return st.median(table[key][c] for c in cs)
        lo, hi = interval(kept, f)
        marks[mark] = lo > 1
        print(f"{mark}: x{f(kept):.3f} ({lo:.3f}-{hi:.3f}) over {len(kept)} conditions")
c_value = fold(set(conds))
marks["c"] = c_value <= 1.10


def c_sim(cs):
    (h1, y1), (h3, y3) = pooled_list(a.one, cs), pooled_list(a.many, cs)
    return (y3 / h3) / (y1 / h1) if y1 and h1 and h3 else float("inf")


print("c: x{:.3f} ({:.3f}-{:.3f}), limit 1.10".format(c_value, *interval(conds, c_sim)))
low = [c for c in conds if c in a.low]
if set(low) != set(a.low):
    sys.exit(f"--low names unknown conditions: {set(a.low) - set(low)}")
est = C.estimate(*pooled(a.many, set(low)), scale)
marks["d"] = est <= 0.01
print("d: {:.2%} ({:.2%}-{:.2%}), k=1 {:.2%}, limit 1.0%".format(
    est, *interval(low, lambda cs: C.estimate(*pooled_list(a.many, cs), scale)), C.estimate(*pooled(a.one, set(low)), scale)))
print(*(f"{m} {'pass' if ok else 'FAIL'}" for m, ok in marks.items()), "=>",
      "INCONCLUSIVE" if len(kept) < 4 else "PASS" if all(marks.values()) else "FAIL")
