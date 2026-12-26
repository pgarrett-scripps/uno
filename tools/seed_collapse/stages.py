#!/usr/bin/env python3
"""stages.py [PREFIX [RUN ..]]: each stage of the debug searches side by side (question 1, H1 of hypotheses.md).

Reference of a search = the best OTHER search of the same run (most own-1% groups), so that no search is compared with itself:
its own-1% proteins ('likely right') and the RT curve of its best stage. An anchor is 'on the curve' within 2 minutes of it."""
import csv
import sys
from pathlib import Path

import numpy as np

D = Path.home() / "Repos/uno-next/experiments/seed_collapse"
csv.field_size_limit(10**9)


def curve(lines):
    k = np.array([[float(v) for v in x.split("\t")] for x in lines if x and x[0] != "#"])
    return k[:, 0], k[:, 1]


def at(cal, x):
    return np.interp(x, *cal)


def groups(path, level=0.01):
    with open(path) as fh:
        return {m for r in csv.DictReader(fh, delimiter="\t") if r["decoy"] == "0" and float(r["q_value"]) <= level for m in r["group_members"].split(";")}


def load(d):
    files = sorted((d / "diag").glob("*.tsv"))
    first = lambda key: next(f for f in files if f.name.split(".", 1)[1].startswith(key))  # noqa: E731
    with open(first("anchors")) as fh:
        a = list(csv.DictReader(fh, delimiter="\t"))
    stages = []
    for f in files:
        name = f.name.split(".", 1)[1].removesuffix(".tsv")
        if name.startswith(("stage", "training")):
            t = f.read_text().splitlines()
            h = dict(x[1:].split("\t", 1) for x in t if x.startswith("#"))
            stages.append((name, float(h["sigma"]), int(h.get("n", -1)), {p for p in h["proteins"].split(";") if p}, curve(t)))
    best = max((s for s in stages if s[2] >= 0), key=lambda s: s[2])
    with open(d / "proteins.tsv") as fh:
        n = sum(r["decoy"] == "0" and float(r["q_value"]) <= 0.01 for r in csv.DictReader(fh, delimiter="\t"))
    return dict(n=n, right=groups(d / "proteins.tsv"), boot=set(first("bootstrap").read_text().split()), stages=stages, cal=best[4], first=curve(first("curve.first").read_text().splitlines()),
                x=np.array([float(r["predicted"]) for r in a]), y=np.array([float(r["observed"]) for r in a]), used=np.array([r["inlier"] == "1" for r in a]), proteins=[set(r["proteins"].split(";")) for r in a])


def show(name, s, ref):
    share = lambda p: f"{len(p & ref['right']) / len(p):.0%}" if p else "-"  # noqa: E731
    on = abs(s["y"] - at(ref["cal"], s["x"])) <= 2
    off = abs(at(s["first"], s["x"]) - at(ref["cal"], s["x"]))
    likely = np.array([bool(p & ref["right"]) for p in s["proteins"]])
    print(f"{name}: {s['n']} groups at own 1%   (reference: {ref['n']})")
    print(f"   bootstrap proteins {len(s['boot'])}, likely right {share(s['boot'])}, Arabidopsis {sum(p.endswith('_ARATH') for p in s['boot'])}")
    print(f"   anchors {len(on)}, of likely right proteins {likely.mean():.0%}, on the reference curve {on.sum()} ({on.mean():.1%}; of those of likely right proteins {on[likely].mean() if likely.any() else np.nan:.1%})")
    print(f"   RANSAC keeps {s['used'].sum()}, on the reference curve {on[s['used']].mean():.0%}; first curve, distance to the reference over the anchors: median {np.median(off):.2f}, 90% {np.quantile(off, .9):.2f} min")
    grid = np.quantile(s["x"], [0.05, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95])
    print("   signed distance along the predicted RT (5, 20, 35, 50, 65, 80, 95%): " + " ".join(f"{v:+.1f}" for v in at(s["first"], grid) - at(ref["cal"], grid)))
    for t, sigma, n, p, cal in s["stages"]:
        o = abs(at(cal, s["x"]) - at(ref["cal"], s["x"]))
        print(f"   {t:20} sigma {sigma:.2f}, curve off by {np.median(o):.2f}/{np.quantile(o, .9):.2f} min, " + (f"{n} proteins at 1%" if n >= 0 else f"{len(p)} training proteins") + f", likely right {share(p)}")
    return np.median(off)


def main(prefix="q1", *runs):
    for r in runs or ("D01", "A05", "E04", "B04"):
        got = {d.name: load(d) for d in sorted(D.glob(f"{prefix}.{r}.*")) if (d / "ok").exists()}
        for k, s in got.items():
            others = [v for j, v in got.items() if j != k]
            if others:
                show(k, s, max(others, key=lambda v: v["n"]))
        print()


if __name__ == "__main__":
    main(*sys.argv[1:])
