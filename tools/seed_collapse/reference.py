#!/usr/bin/env python3
"""reference.py: the reference RT curve of each run (best stage of its best search), written for ransac_seeds"""
import sys

from stages import D, load

for r in sys.argv[1:] or ("D01", "A05", "E04", "B04"):
    best = max((load(d) for d in D.glob(f"q1.{r}.*")), key=lambda s: s["n"])
    (D / f"reference/{r}.tsv").write_text("".join(f"{x}\t{y}\n" for x, y in zip(*best["cal"])))
