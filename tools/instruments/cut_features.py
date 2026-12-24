#!/usr/bin/env python3
"""cut_features.py IN.tsv OUT.tsv TOP MIN_ISOTOPES: charge 2+, 3+ scans, and the TOP most intense
features of the run (0 = all) with at least MIN_ISOTOPES isotope peaks."""
import sys

import polars as pl

path, out, top, isotopes = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
d = pl.read_csv(path, separator="\t", infer_schema=False)  # text stays as koth wrote it
num = lambda c: pl.col(c).cast(pl.Float64)  # noqa: E731
keep = (num("charge") >= 2) & (pl.col("elution_profile").str.count_matches(",") >= 2) & (num("nIsotopes") >= isotopes)
if top:
    level = d["intensityApex"].cast(pl.Float64).sort(descending=True)[min(top, len(d)) - 1]
    keep &= num("intensityApex") >= level
k = d.filter(keep).drop("theoretical_pattern", "isotope_profile", "elution_profile", "hill_ids")
k.write_csv(out, separator="\t", quote_style="never")
print(f"{len(d)} features, {len(k)} kept")
