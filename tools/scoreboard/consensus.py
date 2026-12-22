#!/usr/bin/env python3
"""Offline prototype: combine k searches of one file into one protein list, then
judge depth and calibration against the single searches. No engine code.

  mean    mean binomial score over searches (a protein missing from one scores 0),
          target/decoy pair competition on the mean, then uno's (decoys+1)/targets walk.
          Used for design A (every seed varies) and B (one decoy set, other seeds vary).
  medianq median over searches of uno's own q-value (missing = 1). Design C.

Calibration is the combined entrapment estimate on the design's own q list:
yeast * (1 + n_human / n_yeast) / (human + yeast).
"""
import csv
import statistics as st
from collections import defaultdict


def load(path):
    """[(accession, is_decoy, score, q)] in file order."""
    with open(path) as fh:
        return [(r["accession"], r["decoy"] not in ("0", "False", "false"),
                 float(r["binomial_score"]), float(r["q_value"]))
                for r in csv.DictReader(fh, delimiter="\t")]


def walk(rows):
    """uno's q: (decoys + 1) / targets down the list, then a running minimum from the
    bottom. `rows` are (accession, is_decoy, score), best first."""
    t = d = 0
    q = []
    for _, decoy, _ in rows:
        d += decoy
        t += not decoy
        q.append((d + 1) / t if t else 1.0)
    low = float("inf")
    for i in range(len(q) - 1, -1, -1):
        low = min(low, q[i])
        q[i] = min(low, 1.0)
    return q


def mean_design(searches):
    k, total = len(searches), defaultdict(float)
    for rows in searches:
        for acc, decoy, score, _ in rows:
            total[acc, decoy] += score / k
    kept = [(a, d, s) for (a, d), s in total.items() if s > total.get((a, not d), 0) or
            (s == total.get((a, not d), 0) and d)]
    kept.sort(key=lambda r: (-r[2], not r[1], r[0]))  # decoys first within a tie
    return [(a, s, q) for (a, d, s), q in zip(kept, walk(kept)) if not d]


def medianq_design(searches):
    qs, score = defaultdict(list), defaultdict(float)
    for rows in searches:
        for acc, decoy, s, q in rows:
            if not decoy:
                qs[acc].append(q)
                score[acc] += s / len(searches)
    out = []
    for acc, v in qs.items():
        q = st.median(v + [1.0] * (len(searches) - len(v)))
        out.append((acc, (-q, score[acc]), q))  # rank by q, mean score within ties
    return out


def judge(targets, scale):
    """Depth at 1% and 5% entrapment ratio, and (human, yeast) on the own 1% and 5% lists."""
    rows, own = [], {0.01: [0, 0], 0.05: [0, 0]}
    for acc, key, q in targets:
        h, y = "_HUMAN" in acc, "_YEAST" in acc
        if h == y:
            continue
        rows.append((key, h))
        for cut, c in own.items():
            if q <= cut:
                c[y] += 1
    rows.sort(key=lambda r: (r[0], not r[1]), reverse=True)  # yeast first within a tie
    human = yeast = d1 = d5 = 0
    for _, h in rows:
        human += h
        yeast += not h
        if human:
            r = yeast * scale / human
            d1, d5 = (human if r <= 0.01 else d1), (human if r <= 0.05 else d5)
    return dict(d1=d1, d5=d5, own1=own[0.01], own5=own[0.05])


def estimate(h, y, scale):
    return y * (1 + scale) / (h + y) if h + y else float("nan")
