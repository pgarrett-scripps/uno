#!/usr/bin/env python3
"""Can the mass offset be read from MS1 alone? offset.py FEATURES.tsv ..

Distance in ppm of every feature to every target peptide mass of the entrapment FASTA within
40 ppm. Random pairs are spread smoothly; true pairs pile up at the instrument's offset. No RT,
no scores, no MS2: this is what uno could know before its first calibration round. --value prints
only the offset. The rule is in variants.md."""
import sys
from pathlib import Path

import numpy as np

from make_fasta import digest, read
from mass_error import RESIDUE

W = 40.0
seqs = {p for _, s in read(Path.home() / "Repos/uno-next/experiments/instruments/entrapment.fasta") for p in digest(s) if 7 <= len(p) <= 30 and set(p) <= RESIDUE.keys()}
mass = np.sort([sum(map(RESIDUE.get, p)) + 18.010565 for p in seqs])
for path in (a for a in sys.argv[1:] if a != "--value"):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        c = head.index("massCalib")
        m = np.array([float(line.split("\t", c + 1)[c]) for line in fh])
    lo, hi = np.searchsorted(mass, m * (1 - W / 1e6)), np.searchsorted(mass, m * (1 + W / 1e6))
    n = hi - lo
    i = np.repeat(np.arange(len(m)), n)
    j = np.repeat(lo - np.r_[0, np.cumsum(n)[:-1]], n) + np.arange(n.sum())
    h, e = np.histogram((m[i] / mass[j] - 1) * 1e6, np.arange(-W, W + 1, 1.0))
    x = (e[1:] + e[:-1]) / 2
    out = abs(x) > 15
    fit = np.polyval(np.polyfit(x[out], h[out], 2), x)
    s = h - fit
    noise = s[out].std()
    k = np.convolve(s, np.ones(5) / 5, "same")
    at = int(np.argmax(np.where(abs(x) <= 15, k, -np.inf)))
    near = abs(x - x[at]) <= 6
    centre = (x[near] * np.clip(s[near], 0, None)).sum() / np.clip(s[near], 0, None).sum()
    if "--value" in sys.argv:
        print(f"{centre:.2f}")
        continue
    print(f"{Path(path).name[:60]}: {len(m)} features, {h.sum() / len(m):.0f} pairs each; excess peak at {centre:+.1f} ppm, height {s[at] / noise:.1f} x noise, {s[near].sum():.0f} excess pairs")
    print("   excess per ppm / noise, -15 to +15:", " ".join(f"{v:.0f}" for v in (s / noise)[abs(x) <= 15]))
