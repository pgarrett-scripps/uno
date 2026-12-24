#!/usr/bin/env python3
"""Per-file summary and A/B directions: report.py PROFILE SEED [NAME ..]

Estimated error of uno's own 1% list: Arabidopsis groups x (1 + 1/r) / all accepted target
groups, r = distinct Arabidopsis / distinct three-species peptides searched. The interval
is the exact binomial one over protein groups. A/B: for groups in both own-1% lists, the median log2 ratio of the
peptide ions quantified in both runs, centred on the median human group. Expected log2 A/B:
human 0, yeast +1, E. coli -2."""
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import beta

ROOT = Path.home() / "Repos/uno-next/experiments/instruments/search"
R, LEVEL, TAGS = 0.4813, 0.01, ("HUMAN", "YEAST", "ECOLI", "ARATH")


def species(members):
    found = {t for t in TAGS for m in members.split(";") if m.split("|")[-1].endswith("_" + t)}
    return found.pop() if len(found) == 1 else "mixed"


def table(path):
    with open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def accepted(base):
    """leading accession -> (species, members) of the target groups at uno's own 1%"""
    return {p["accession"]: (species(p["group_members"]), p["group_members"].split(";"))
            for p in table(f"{base}.proteins.tsv") if p["decoy"] == "0" and float(p["q_value"]) <= LEVEL}


def estimate(labels):
    """point and exact (Clopper-Pearson) 95% interval; a bootstrap gives 0 to 0 for lists without Arabidopsis"""
    n, k = len(labels), sum(s == "ARATH" for s in labels)
    if not n:
        return np.nan, np.nan, np.nan
    low, high = beta.ppf(0.025, k, n - k + 1) if k else 0.0, beta.ppf(0.975, k + 1, n - k)
    return tuple(np.array([k / n, low, high]) * (1 + 1 / R))


def ions(base, groups):
    owner = {m: g for g, (_, ms) in groups.items() for m in ms}
    out = {}
    for r in table(f"{base}.lfq.tsv"):
        g = {owner.get(p) for p in r["proteins"].split(";")}
        x = float(list(r.values())[-1])
        if r["decoy"] == "0" and len(g) == 1 and None not in g and x > 0:
            out[r["peptide"], r["charge"]] = (g.pop(), np.log2(x))
    return out


def summary(base):
    groups, log = accepted(base), Path(f"{base}.log").read_text()
    n, last = Counter(s for s, _ in groups.values()), lambda p: (re.findall(p, log) or [("?",) * 3])[-1]
    e = estimate([s for s, _ in groups.values()])
    pick = lambda x: x if isinstance(x, str) else x[0]  # noqa: E731
    boot = last(r"mass-anchor bootstrap: .*?p=([\d.]+), mass shift=(-?[\d.]+) ppm sigma=([\d.]+)")
    # calibration the search settled on: the stage with most proteins (rt_sig in minutes)
    stages = re.findall(r"mass-anchor stage \d: (\d+) confident \(rt_sig ([\d.]+), mass (-?[\d.]+)\+/-([\d.]+)ppm", log)
    s = max(stages, key=lambda x: int(x[0]), default=("?",) * 4)
    settled = f"; best stage: mass shift {s[2]} ppm, sigma {s[3]} ppm, rt_sig {s[1]} min"
    print(f"{base.name}\n  hills {pick(last(r'koth: (\d+) hills'))}, features {pick(last(r'loaded (\d+) features'))}; background p {boot[0]}, mass shift {boot[1]} ppm, sigma {boot[2]} ppm; "
          f"RT residual {pick(last(r'median .residual. = ([\d.]+) min'))} min{settled}\n  own 1%: {len(groups)} groups: " + ", ".join(f"{t} {n[t]}" for t in (*TAGS, "mixed")) +
          f"; estimated error {e[0]:.2%} (95% {e[1]:.2%} to {e[2]:.2%})")
    return groups


def directions(a, b):
    ga, gb = accepted(a), accepted(b)
    ia, ib = ions(a, ga), ions(b, gb)
    d = defaultdict(list)
    for k in ia.keys() & ib.keys():
        if ia[k][0] == ib[k][0]:
            d[ia[k][0]].append(ia[k][1] - ib[k][1])
    kind = defaultdict(list)
    for g, v in d.items():
        kind[ga[g][0]].append(np.median(v))
    if not kind["HUMAN"]:
        return print(f"A/B {a.name}: no human group in both")
    mid = np.median(kind["HUMAN"])
    text = []
    for t, sign in (("HUMAN", 0), ("YEAST", 1), ("ECOLI", -1)):
        v = np.array(kind[t]) - mid
        text.append(f"{t} n={len(v)}" + (f" median {np.median(v):+.2f}" + (f" right way {np.mean(v * sign > 0):.0%}" if sign else f" SD {1.4826 * np.median(abs(v)):.2f}") if len(v) else ""))
    print(f"A/B {a.name}\n  " + "; ".join(text))


if __name__ == "__main__":
    folder = ROOT / sys.argv[1] / f"seed{sys.argv[2]}"
    names = sys.argv[3:] or sorted(p.name[:-3] for p in folder.glob("*.ok"))
    pooled = {}
    for n in names:
        pooled[n] = summary(folder / n)
    for n in names:
        if "_A_" in n and (o := n.replace("_A_", "_B_")) in names:
            directions(folder / n, folder / o)
