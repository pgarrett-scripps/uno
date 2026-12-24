#!/usr/bin/env python3
"""quant.py: what the cut costs in quantification, from the finished development searches (no mark).

A/B pairs Beta_01 and Gamma_01, seeds 0-2, base and t100. A group's log2 A/B is the median over peptide ions
quantified in both runs for the same own-1% group, centred on the median human group of that arm. Error is
against the mixture (human 0, yeast +1, E. coli -2). `shared`: groups with a ratio in both arms; `all`: each arm's own.
Bias = median error, SD = 1.4826 x median absolute deviation, |error| = median absolute error. Medians over the 3 seeds."""
import sys
from collections import defaultdict

import evaluate as V
import numpy as np
import report as R

TRUE = {"HUMAN": 0, "YEAST": 1, "ECOLI": -2}


def ratios(arm, seed, sample):
    a, b = (V.at(arm, seed, f"{c}_Sample_{sample}") for c in "AB")
    ga, gb = R.accepted(a), R.accepted(b)
    ia, ib = R.ions(a, ga), R.ions(b, gb)
    d = defaultdict(list)
    for k in ia.keys() & ib.keys():
        if ia[k][0] == ib[k][0]:
            d[ia[k][0]].append(ia[k][1] - ib[k][1])
    out = {g: (ga[g][0], float(np.median(v)), len(v)) for g, v in d.items() if ga[g][0] in TRUE}
    mid = np.median([x for s, x, _ in out.values() if s == "HUMAN"])
    return {g: (s, x - mid - TRUE[s], n) for g, (s, x, n) in out.items()}


def main():
    print("sample, groups, species: arm n | bias | SD | |error| | ions per group (medians over seeds)")
    for sample in ("Beta_01", "Gamma_01"):
        d = {(arm, s): ratios(arm, s, sample) for arm in ("base", "t100") for s in V.SEEDS}
        for which in ("shared", "all"):
            for species in TRUE:
                line = []
                for arm in ("base", "t100"):
                    rows = []
                    for s in V.SEEDS:
                        both = d["base", s].keys() & d["t100", s].keys()
                        v = [x for g, x in d[arm, s].items() if x[0] == species and (which == "all" or g in both)]
                        e = np.array([x[1] for x in v])
                        rows.append((len(v), np.median(e), 1.4826 * np.median(abs(e - np.median(e))), np.median(abs(e)), np.median([x[2] for x in v])) if len(v) else (0,) + (np.nan,) * 4)
                    m = np.nanmedian(np.array(rows, float), axis=0)
                    line.append(f"{arm} {m[0]:.0f} | {m[1]:+.3f} | {m[2]:.3f} | {m[3]:.3f} | {m[4]:.1f}")
                print(f"  {sample:8} {which:6} {species:5}  " + "   ".join(line))


if __name__ == "__main__":
    sys.exit(main())
