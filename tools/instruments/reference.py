#!/usr/bin/env python3
"""Reference peptide ions of one development file from sageplus's Sage results (read only):
reference.py RESULTS.parquet FILE_NAME OUT.tsv

Target PSMs at 1% spectrum and peptide FDR, best score per peptide and charge. `searchable` marks
ions uno can find at all: no missed cleavage, 7-30 residues, no modification but carbamidomethyl.
Only rows of the named file are read into the table; Synapt results also hold the held-out file."""
import sys

import polars as pl

path, name, out = sys.argv[1:]
d = pl.scan_parquet(path).filter((pl.col("filename").str.contains(name, literal=True)) & (pl.col("is_decoy") == False) & (pl.col("rank") == 1)  # noqa: E712
                                 & (pl.col("spectrum_q") <= 0.01) & (pl.col("peptide_q") <= 0.01)).collect()
if "is_entrapment" in d.columns:
    d = d.filter(~pl.col("is_entrapment").fill_null(False))
n = len(d)
bare = pl.col("peptide").str.replace_all(r"C\[[^\]]*\]", "C")
d = (d.sort("sage_discriminant_score", descending=True).unique(["peptide", "charge"], keep="first", maintain_order=True)
     .with_columns(searchable=(~bare.str.contains(r"[\[\-]")) & (pl.col("missed_cleavages") == 0) & pl.col("peptide_len").is_between(7, 30))
     .select("peptide", "charge", "calcmass", "rt", "proteins", "searchable", "precursor_ppm"))
d.write_csv(out, separator="\t")
print(f"{name}: {n} PSMs, {len(d)} ions, {d['peptide'].n_unique()} peptides, {d['searchable'].sum()} ions uno can find; RT {d['rt'].min():.1f}-{d['rt'].max():.1f}; "
      f"instrument precursor error median {d['precursor_ppm'].median():.2f} ppm")
