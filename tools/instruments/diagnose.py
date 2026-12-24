#!/usr/bin/env python3
"""Where the MS2-identified peptides are among the features: diagnose.py REF.tsv PICKER=features.tsv ..

For each reference ion uno can find (reference.py): features of its charge whose elution range,
widened by 0.3 min, holds the identification time, within 30 ppm. The most intense one is taken.
Errors of 20 to 30 ppm measure the flat level of chance hits, which is removed from the error
distribution. Then every noise cut: features left and reference ions kept (within 3 SD)."""
import sys

import numpy as np
import polars as pl

PROTON, WIDE, PAD = 1.00727646688, 30.0, 0.3


def matches(ref, f):
    """(ref index, feature index, ppm) of all pairs of equal charge and time within WIDE ppm"""
    out = []
    for z in np.unique(ref["charge"]):
        a, b = np.flatnonzero(ref["charge"] == z), np.flatnonzero(f["charge"] == z)
        b = b[np.argsort(f["mass"][b])]
        m = f["mass"][b]
        lo, hi = np.searchsorted(m, ref["mass"][a] * (1 - WIDE / 1e6)), np.searchsorted(m, ref["mass"][a] * (1 + WIDE / 1e6))
        n = hi - lo
        i = np.repeat(a, n)
        j = b[np.repeat(lo, n) + np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)]
        ok = (f["start"][j] - PAD <= ref["rt"][i]) & (ref["rt"][i] <= f["end"][j] + PAD)
        out.append(np.stack([i[ok], j[ok]]))
    i, j = np.concatenate(out, 1)
    return i, j, (f["mass"][j] / ref["mass"][i] - 1) * 1e6


def error_shape(ppm):
    """centre and SD of the errors above the flat chance level, and the chance share within 10 ppm"""
    h, e = np.histogram(ppm, np.arange(-WIDE, WIDE + 0.5, 0.5))
    x = (e[1:] + e[:-1]) / 2
    flat = h[abs(x) > 20].mean()
    s = np.clip(h - flat, 0, None) * (abs(x) <= 20)
    c = np.cumsum(s) / s.sum()
    q = [np.interp(p, c, x + 0.25) for p in (0.16, 0.5, 0.84)]
    return q[1], (q[2] - q[0]) / 2, flat * 40 / max((abs(ppm) <= 10).sum(), 1), s.sum()


def main(path, *sets):
    r = pl.read_csv(path, separator="\t").filter(pl.col("searchable"))
    ref = dict(mass=r["calcmass"].to_numpy(), charge=r["charge"].to_numpy(), rt=r["rt"].to_numpy())
    print(f"{path.split('/')[-1]}: {len(r)} reference ions")
    for item in sets:
        name, file = item.split("=", 1)
        d = pl.read_csv(file, separator="\t", columns=["massCalib", "rtStart", "rtEnd", "intensityApex", "charge", "nIsotopes", "nScans", "cosine_score", "isotope_score", "combined_score", "elution_profile"])
        d = d.with_columns(length=pl.col("elution_profile").str.count_matches(",") + 1).drop("elution_profile")
        f = dict(mass=d["massCalib"].to_numpy(), start=d["rtStart"].to_numpy(), end=d["rtEnd"].to_numpy(), charge=d["charge"].to_numpy(), y=d["intensityApex"].to_numpy())
        i, j, ppm = matches(ref, f)
        order = np.lexsort((-f["y"][j], i))
        first = order[np.r_[True, np.diff(i[order]) > 0]]
        bi, bj, e = i[first], j[first], ppm[first]
        mid, sd, chance, real = error_shape(e)
        rank = np.argsort(np.argsort(-f["y"])) / len(f["y"])
        near = abs(e - mid) < 3 * sd
        print(f"\n== {name}: {len(d)} features, {(f['charge'] >= 2).mean():.0%} charge 2+")
        print(f"  a feature at the right charge and time: {len(bi) / len(r):.1%} within 30 ppm, {(abs(e) <= 10).sum() / len(r):.1%} within 10 ppm; above chance {real / len(r):.1%}")
        print(f"  mass error: centre {mid:+.2f} ppm, SD {sd:.2f} ppm; outside uno's 10 ppm {(abs(e[near]) > 10).mean():.1%}; intensity rank of the reference features (25/50/75/95%): "
              + "/".join(f"{v:.1%}" for v in np.percentile(rank[bj[near]], [25, 50, 75, 95])))
        cuts = {"none": None, "charge 2+": pl.col("charge") >= 2, "scans 3+": pl.col("length") >= 3, "scans 5+": pl.col("length") >= 5, "isotopes 3+": pl.col("nIsotopes") >= 3,
                "isotopes 4+": pl.col("nIsotopes") >= 4, "isotope score 0.9+": pl.col("isotope_score") >= 0.9, "combined 0.85+": pl.col("combined_score") >= 0.85}
        cuts["2+, 3 isotopes, 3 scans"] = cuts["charge 2+"] & cuts["isotopes 3+"] & cuts["scans 3+"]
        cuts["2+, 3 isotopes, 5 scans"] = cuts["charge 2+"] & cuts["isotopes 3+"] & cuts["scans 5+"]
        cuts["Bruker gate"] = cuts["isotopes 4+"] & cuts["combined 0.85+"]
        base = np.unique(i[(abs(ppm - mid) < 3 * sd)]).size
        order = np.sort(f["y"])[::-1]
        for n in (400_000, 200_000, 100_000, 50_000, 25_000):
            top = pl.col("intensityApex") >= order[min(n, len(d)) - 1]
            cuts[f"top {n // 1000}k"] = top
            cuts[f"top {n // 1000}k, 2+, 3 scans"] = top & cuts["charge 2+"] & cuts["scans 3+"]
            if n in (400_000, 100_000):
                cuts[f"top {n // 1000}k, 2+, 3 isotopes, 3 scans"] = top & cuts["2+, 3 isotopes, 3 scans"]
        for label, c in cuts.items():
            keep = np.ones(len(d), bool) if label == "none" else d.select(c.alias("k"))["k"].to_numpy()
            hit = keep[j] & (abs(ppm - mid) < 3 * sd)
            print(f"  {label:38s} {keep.sum():9d} features ({keep.mean():5.1%}), reference ions kept {np.unique(i[hit]).size / max(base, 1):6.1%}")


if __name__ == "__main__":
    main(*sys.argv[1:])
