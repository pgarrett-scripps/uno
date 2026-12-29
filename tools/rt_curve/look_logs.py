#!/usr/bin/env python3
"""look_logs.py: question 3 and L1-L5 of look.md, from the 288 old and 288 new logs of the judged round"""
import csv
import math
import re
import statistics as st
from pathlib import Path

import judge as J
import polars as pl
import run as X

WINDOW = 0.3
rng = {}


def rt_range(kind, arm, name):
    t = X.inputs(kind, arm, name, 0)[0]
    if t not in rng:
        v = pl.read_csv(t, separator="\t", columns=["rtApex"])["rtApex"]
        rng[t] = v.max() - v.min()
    return rng[t]


def log(which, *u):
    p = str((J.old_base if which == "old" else J.new_base)(*u)).removesuffix(".tsv")
    text = Path(f"{p}.log").read_text()
    f = lambda pat: next(iter(re.findall(pat, text)), None)  # noqa: E731  the first curve only, retries come later
    a, i, s = f(r"mass-anchor bootstrap: (\d+) confident target proteins, (\d+) anchor peptides, p=([\d.]+)"), f(r"RT calibration: (\d+) RANSAC inliers"), f(r"rt_sig ([\d.]+)")
    return dict(prot=int(a[0]), anchors=int(a[1]), p=float(a[2]), inl=int(i or 0), sig=float(s) if s else math.nan)


def group(k, a, r):
    return f"{k} {a}" if k != "B" else "B Astral" if "astral" in r else "B FAIMS" if "faims" in r else "B HeLa 5 min"


def auc(good, bad):
    if len(good) < 5 or len(bad) < 5:
        return f"-- ({len(good)}, {len(bad)})"
    return f"{sum((g > b) + (g == b) / 2 for g in good for b in bad) / len(good) / len(bad):.2f} ({len(good)}, {len(bad)})"


rows = []
for k, a, r in X.ROUND:
    for s in X.SEEDS:
        o, n = log("old", k, a, r, s), log("new", k, a, r, s)
        assert (o["anchors"], o["prot"]) == (n["anchors"], n["prot"]), (k, a, r, s)
        d = [J.load(w, k, a, r, s) for w in ("old", "new")]
        c, m = 2 * WINDOW / rt_range(k, a, r), max(o["anchors"], 1)
        so, sn = o["inl"] / m, n["inl"] / m
        x = J.ratio(d[1]["d5"], d[0]["d5"])
        rows.append(dict(set=k, arm=a, run=r, seed=s, group=group(k, a, r), minutes=2 * WINDOW / c, proteins=o["prot"], anchors=o["anchors"], p=o["p"], old_pairs=o["inl"], new_pairs=n["inl"], chance=c, old_share=so, new_share=sn,
                         old_excess=(so - c) / (1 - c), new_excess=(sn - c) / (1 - c), enrich=sn / c, z=(n["inl"] - m * c) / math.sqrt(m * c * (1 - c)), pairs_ratio=n["inl"] / max(o["inl"], 1), old_sig=o["sig"], new_sig=n["sig"],
                         sig_ratio=n["sig"] / o["sig"], d5_old=d[0]["d5"], d5_new=d[1]["d5"], ratio=x, outcome="better" if x >= 1.1 else "worse" if x <= .9 else "same"))
with open(X.OUT / "look_logs.tsv", "w") as fh:
    w = csv.DictWriter(fh, rows[0], delimiter="\t")
    w.writeheader()
    w.writerows(rows)

print("group: searches; better/same/worse | medians: RT range min, anchors, p | pairs old > new, share old > new, chance, excess old > new | first rt_sig old > new")
for g in dict.fromkeys(x["group"] for x in rows):
    v = [x for x in rows if x["group"] == g]
    m = lambda c: st.median(z for x in v if not math.isnan(z := x[c]))  # noqa: E731, B023
    print(f"  {g:13} {len(v):3}; {'/'.join(str(sum(x['outcome'] == o for x in v)) for o in ('better', 'same', 'worse')):9} | {m('minutes'):5.1f} {m('anchors'):5.0f} {m('p'):.3f} | {m('old_pairs'):4.0f} > {m('new_pairs'):4.0f}  {m('old_share'):5.1%} > {m('new_share'):5.1%}  {m('chance'):.1%}  {m('old_excess'):5.1%} > {m('new_excess'):5.1%} | {m('old_sig'):.2f} > {m('new_sig'):.2f}")
v = [x for x in rows if x["group"] == "B Astral"]
print(f"L1: new excess under 0.15 in {sum(x['new_excess'] < .15 for x in v)} of {len(v)} Astral searches; over 0.5 in {sum(x['new_excess'] > .5 for x in rows if x['group'] in ('B HeLa 5 min', 'B FAIMS'))} of {sum(x['group'] in ('B HeLa 5 min', 'B FAIMS') for x in rows)} HeLa and FAIMS")

print("\nAUC, better against worse (searches better, worse); over 0.5 = larger where the new curve is better")
sets = {"all": rows, "base arms": [x for x in rows if x["arm"] == "base"], "C base": [x for x in rows if x["group"] == "C base"], "A base": [x for x in rows if x["group"] == "A base"], "Astral": v}
print("  " + " " * 12 + "".join(f"{s:>19}" for s in sets))
for c in ("minutes", "anchors", "proteins", "p", "old_pairs", "old_share", "old_excess", "new_pairs", "new_share", "new_excess", "enrich", "z", "pairs_ratio", "old_sig", "new_sig", "sig_ratio"):
    print(f"  {c:12}" + "".join(f"{auc(*([x[c] for x in t if x['outcome'] == o and not math.isnan(x[c])] for o in ('better', 'worse'))):>19}" for t in sets.values()))
print("\nL5, first rt_sig larger with the new curve, share of searches: " + ", ".join(f"{g} {o} {sum(x['sig_ratio'] > 1 for x in t)}/{len(t)}" for g in ("B Astral", "C base") for o in ("better", "same", "worse") if (t := [x for x in rows if x["group"] == g and x["outcome"] == o and not math.isnan(x["sig_ratio"])])))
