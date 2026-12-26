#!/usr/bin/env python3
"""cross.py: H7, the first curve exchanged between the search with and without the top 100k cut (same run and seed)"""
from stages import D, load

for r, s in (("D01", 0), ("A05", 1), ("E04", 2)):
    no, cut = ([load(D / f"{q}.{r}.{i}") for i in range(3)] for q in ("q1", "q4"))
    for arm, own, name, other in (("t100", cut, "top 100k search, curve of the uncut one", "q1"), ("base", no, "uncut search, curve of the top 100k one", "q4")):
        x = load(D / f"cross.{r}.{s}.{arm}")
        half = max(v["n"] for v in own) / 2
        steps = " ".join(str(n) for t, _, n, _, _ in x["stages"] if n >= 0 and ".x1.00.floor0" in t)
        print(f"{r} seed {s}, {name}: {own[s]['n']} becomes {x['n']} ({'good' if x['n'] >= half else 'BAD'}, line {half:.0f}); proteins per RT stage at sigma x1.0: {steps}")
