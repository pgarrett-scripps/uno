#!/usr/bin/env python3
"""cut_features.py IN.tsv OUT.tsv TOP MIN_ISOTOPES [OFFSET]: charge 2+, 3+ scans, and the TOP most
intense features of the run (0 = all) with at least MIN_ISOTOPES isotope peaks. With OFFSET, the
masses are corrected for an instrument that measures OFFSET ppm too high (negative: too low)."""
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
offset = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
if offset:
    k = k.with_columns((num(c) / (1 + offset / 1e6)).round(6).cast(pl.String).alias(c) for c in ("massCalib", "mz"))
k.write_csv(out, separator="\t", quote_style="never")
print(f"{len(d)} features, {len(k)} kept, offset {offset:+.2f} ppm removed")
