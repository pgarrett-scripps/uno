#!/usr/bin/env python3
"""cut.py ARM IN.tsv OUT.tsv: the feature list of one arm (arms.md). The N most intense are counted over
all features of the run, before the charge and scan conditions. Every arm, base too, loses the same
columns uno does not read, so arms differ in rows only."""
import sys

import polars as pl

arm, path, out = sys.argv[1:]
d = pl.read_csv(path, separator="\t", infer_schema=False)  # text stays as koth wrote it
top = {"base": None, "clean": None, "t200": 200_000, "t100": 100_000, "t50": 50_000, "r25": len(d) // 4}[arm]
keep = pl.lit(True)
if arm != "base":
    keep = (pl.col("charge").cast(pl.Float64) >= 2) & (pl.col("elution_profile").str.count_matches(",") >= 2)
if top:
    level = d["intensityApex"].cast(pl.Float64).sort(descending=True)[min(top, len(d)) - 1]
    keep &= pl.col("intensityApex").cast(pl.Float64) >= level
k = d.filter(keep).drop("theoretical_pattern", "isotope_profile", "elution_profile", "hill_ids")
k.write_csv(out, separator="\t", quote_style="never")
print(f"{arm}: {len(d)} features, {len(k)} kept")
