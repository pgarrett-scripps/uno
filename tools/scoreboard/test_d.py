#!/usr/bin/env python3
"""Test D: the frozen seed consensus on Astral loads uno never searched. Written before any search.

  test_d.py K1_RUN K3_RUN --seeds 0 1 2

Design: agent-teams projects/uno/notes/2026-12-23-consensus-astral-test.md. A unit is one
file in one arm: the median over seeds, k = 3 over k = 1. A file's value is the mean of its
two arms on the log scale; the statistic is the median file. Intervals resample files within
load. All marks are required:
  a  own-1% human list: median at least 1.10, 95% lower end above 1
  b  ranking depth at 5%: 95% lower end above 1
  c  own-1% yeast/human, pooled, all yeast proteins, over k = 1: fails only if the ratio is
     above 1.10 AND its 95% lower end is above 1 (Astral lists hold few yeast hits)
  d  own-1% estimated error of k = 3, pooled, WITHOUT yeast proteins that share a tryptic
     peptide with a human protein: at most 1.0%. The 95% upper
     end must be at most 1.5% by this estimate and by the one with all yeast proteins."""
import argparse
import csv
import math
import random
import re
import statistics as st
import sys

import consensus as C
import scoreboard as S


def digest(seq):
    """Tryptic peptides, 7-30 residues, up to one missed cleavage, I = L."""
    p = [x for x in re.findall(r".*?(?:[KR](?!P)|$)", seq.replace("I", "L")) if x]
    return {q for i in range(len(p)) for q in (p[i], "".join(p[i:i + 2])) if 7 <= len(q) <= 30}


def sharing_yeast(fasta):
    """Accessions of the yeast proteins with a peptide also found in a human protein, and all yeast."""
    seqs, name = {}, None
    with open(fasta) as fh:
        for line in fh:
            if line[0] == ">":
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line.strip())
    human = set().union(*(digest("".join(s)) for n, s in seqs.items() if "_HUMAN" in n))
    yeast = {n for n in seqs if "_YEAST" in n}
    return {n for n in yeast if digest("".join(seqs[n])) & human}, yeast


def own_list(path, shared):
    """(human, yeast, yeast without sharers) groups at reported q <= 1%."""
    h = y = clean = 0
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["decoy"] != "0" or float(r["q_value"]) > 0.01:
                continue
            members = r["group_members"].split(";")
            if any("_HUMAN" in m for m in members):
                h += 1
            elif any("_YEAST" in m for m in members):
                y += 1
                clean += not any(m in shared for m in members)
    return h, y, clean


def main():
    p = argparse.ArgumentParser()
    p.add_argument("one")
    p.add_argument("many")
    p.add_argument("--seeds", nargs="+", type=int, required=True)
    a = p.parse_args()
    inp = S.inputs()
    load = {f["dataset"]: f["load"] for f in inp["files"]}
    loads = list(dict.fromkeys(load.values()))
    want = [(arm, d, s) for arm in S.ARMS for d in load for s in a.seeds]
    runs = {}
    for n, k in ((a.one, 1), (a.many, 3)):
        C.require_passes(S.RUNS / n, k)
        runs[n] = S.load(n, inp)
        missing = [w for w in want if w not in runs[n]]
        if missing:
            sys.exit(f"{n}: {len(missing)} of {len(want)} searches missing")
    shared, yeast = sharing_yeast(inp["fasta"])
    scale, clean_scale = inp["n_human"] / inp["n_yeast"], inp["n_human"] / (inp["n_yeast"] - len(shared))
    if len(yeast) != inp["n_yeast"]:
        sys.exit("inputs.json and the FASTA disagree on the number of yeast proteins")
    print(f"{len(load)} files, {len(want)} searches per k; {len(shared)} of {len(yeast)} yeast proteins share a peptide with human")
    own = {(n, *w): own_list(S.RUNS / n / "{}.{}.{}.tsv".format(*w), shared) for n in runs for w in want}

    def unit(n, arm, d, key):
        return st.median(runs[n][arm, d, s][key] for s in a.seeds)

    def value(d, key, arms=S.ARMS):
        return math.exp(st.mean(math.log(max(1, unit(a.many, arm, d, key)) / max(1, unit(a.one, arm, d, key))) for arm in arms))

    def pooled(n, ds, arms=S.ARMS):
        v = [own[n, arm, d, s] for arm in arms for d in ds for s in a.seeds]
        return [sum(x) for x in zip(*v)]

    def both(n, ds, arms=S.ARMS):
        h, y, c = pooled(n, ds, arms)
        return C.estimate(h, y, scale), C.estimate(h, c, clean_scale)

    def fold(ds):
        (h1, y1, _), (h3, y3, _) = pooled(a.one, ds), pooled(a.many, ds)
        return (y3 / h3) / (y1 / h1) if y1 and h1 and h3 else float("inf")

    def interval(f, draws=4000):
        rng, groups = random.Random(0), [[d for d in load if load[d] == c] for c in loads]
        v = sorted(f([d for g in groups for d in rng.choices(g, k=len(g))]) for _ in range(draws))
        return v[int(draws * 0.025)], v[int(draws * 0.975) - 1]

    val = {k: {d: value(d, k) for d in load} for k in ("h", "d5", "d1")}
    print("\nload | files | k=1 5% depth | own-1% list x | 5% depth x | 1% depth x | human, yeast (without sharers) k=1 > k=3 | "
          "estimate all yeast k=1 > k=3 | without sharers k=1 > k=3")
    for c in loads:
        ds = [d for d in load if load[d] == c]
        o, m, eo, em = pooled(a.one, ds), pooled(a.many, ds), both(a.one, ds), both(a.many, ds)
        print(f"{c} | {len(ds)} | {st.median(unit(a.one, arm, d, 'd5') for arm in S.ARMS for d in ds):.0f} | "
              + " | ".join(f"{st.median(val[k][d] for d in ds):.3f}" for k in ("h", "d5", "d1"))
              + f" | {o[0]}, {o[1]} ({o[2]}) > {m[0]}, {m[1]} ({m[2]}) | {eo[0]:.2%} > {em[0]:.2%} | {eo[1]:.2%} > {em[1]:.2%}")
    for arm in S.ARMS:
        eo, em = both(a.one, load, (arm,)), both(a.many, load, (arm,))
        print(f"{arm}: own-1% list x{st.median(value(d, 'h', (arm,)) for d in load):.3f}; all yeast {eo[0]:.2%} > {em[0]:.2%}; "
              f"without sharers {eo[1]:.2%} > {em[1]:.2%}")
    print("files, own-1% list:", ", ".join(f"{d} {v:.2f}" for d, v in val["h"].items()), "\n")

    marks = {}
    for mark, key, least in (("a", "h", 1.10), ("b", "d5", 0)):
        m, (lo, hi) = st.median(val[key].values()), interval(lambda ds, key=key: st.median(val[key][d] for d in ds))
        marks[mark] = m >= least and lo > 1
        print(f"{mark}: x{m:.3f} ({lo:.3f}-{hi:.3f}){', needs 1.10 and lower end above 1' if least else ', needs lower end above 1'}")
    c_value = fold(list(load))
    lo, hi = interval(fold)
    marks["c"] = not (c_value > 1.10 and lo > 1)
    print(f"c: x{c_value:.3f} ({lo:.3f}-{hi:.3f}), all yeast; fails if above 1.10 with the lower end above 1")
    full, clean = both(a.many, load)
    ends = [interval(lambda ds, i=i: both(a.many, ds)[i]) for i in (0, 1)]
    marks["d"] = clean <= 0.01 and max(hi for _, hi in ends) <= 0.015
    k1 = both(a.one, load)
    print("d: {:.2%} ({:.2%}-{:.2%}) without sharers, limit 1.0%; k=1 {:.2%}".format(clean, *ends[1], k1[1]))
    print("   {:.2%} ({:.2%}-{:.2%}) all yeast; k=1 {:.2%}; both upper ends at most 1.5%".format(full, *ends[0], k1[0]))
    print(*(f"{m} {'pass' if ok else 'FAIL'}" for m, ok in marks.items()), "=>", "PASS" if all(marks.values()) else "FAIL")


if __name__ == "__main__":
    main()
