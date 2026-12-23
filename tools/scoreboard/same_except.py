#!/usr/bin/env python3
"""Check that two runs differ only in one protein-table column.

  same_except.py NEW_RUN OLD_RUN COLUMN EXPECTED"""
import csv
import sys

import scoreboard as S

new, old, column, expected = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])


def read(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [r.pop(column) for r in rows], rows


n = bad = 0
for p in sorted((S.RUNS / new).glob("*.tsv")):
    (v, rows), (_, before) = read(p), read(S.RUNS / old / p.name)
    n += 1
    bad += rows != before
    x = sorted(float(r) for r, row in zip(v, rows) if row["decoy"] == "0" and float(row["q_value"]) <= 0.01)
    print("same" if rows == before else "DIFFERENT", p.name,
          f"median {column} at 1%: {x[len(x) // 2]:.3f}" if x else "no proteins at 1%")
print(f"{n} files, {bad} different")
sys.exit(bool(bad) or n != expected)
