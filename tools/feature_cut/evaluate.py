#!/usr/bin/env python3
"""evaluate.py [seen]: the development round of arms.md. `seen` prints only A Alpha_01 seed 0, base and t100.

Fixed before any result of the round was read:
- depth at 5%: the largest number of target groups from the top of uno's list with
  Arabidopsis x (1 + 1/r) / groups at most 5%.
- ratio: arm / base in the same run and seed; per run the median over seeds; per arm the median over runs.
- pooled estimate: Arabidopsis x (1 + 1/r) / groups over the five own-1% lists of a seed; median over seeds.
- route 1: arm with the largest median depth ratio at 5% among arms with a pooled estimate of at most 1.5% (t100 within 2%);
  passes with a median of at least 1.10 and all five runs above 1.
- route 2, only if route 1 fails (set after A Alpha_01 was seen, before the round was read): the same at 2%, and the chosen
  arm keeps a median depth ratio of at least 0.97 at 5%. It only allows the one confirmation, judged at 2%.
- lost: groups of base's own-1% list with no member in the arm's. Yardstick: base against base with another seed.
  Their intensity rank is among base's groups, by the most intense peptide ion (0% = most intense)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "instruments"))
import report as R  # noqa: E402

ROOT = Path.home() / "Repos/uno-next/experiments/feature_cut/search"
RAW = R.ROOT / "bundled"
RUNS = ["B_Sample_Alpha_01", "A_Sample_Beta_01", "B_Sample_Beta_01", "A_Sample_Gamma_01", "B_Sample_Gamma_01"]
ARMS, SEEDS = ["base", "clean", "t200", "t100", "t50", "r25"], (0, 1, 2)
FACTOR = 1 + 1 / R.R
LEVELS = (0.01, 0.015, 0.02, 0.03, 0.05, 0.10)
at = lambda arm, seed, run, root=ROOT: (root if arm is None else root / arm) / f"seed{seed}" / f"LFQ_Orbitrap_DDA_Condition_{run}"  # noqa: E731
med = lambda v: float(np.median(v))  # noqa: E731


def load(base):
    if not Path(f"{base}.ok").exists():
        sys.exit(f"missing: {base}")
    rows = [(R.species(p["group_members"]), float(p["q_value"]), set(p["group_members"].split(";"))) for p in R.table(f"{base}.proteins.tsv") if p["decoy"] == "0"]
    a = np.cumsum([s == "ARATH" for s, _, _ in rows])
    depth = {}
    for level in LEVELS:
        good = np.flatnonzero(a * FACTOR / np.arange(1, len(rows) + 1) <= level)
        depth[level] = (int(good[-1]) + 1, int(a[good[-1]])) if len(good) else (0, 0)
    own = [r for r in rows if r[1] <= R.LEVEL]
    return dict(own=own, n=len(own), arath=sum(s == "ARATH" for s, _, _ in own), mixed=sum(s == "mixed" for s, _, _ in own),
                at=depth, depth=depth[0.05][0], arath5=depth[0.05][1])


def intensity(base, own):
    owner = {m: i for i, (_, _, ms) in enumerate(own) for m in ms}
    top, ions = np.zeros(len(own)), 0
    for r in R.table(f"{base}.lfq.tsv"):
        g = {owner.get(p) for p in r["proteins"].split(";")}
        if r["decoy"] == "0" and len(g) == 1 and None not in g:
            i, x = g.pop(), float(r["intensityApex"])
            top[i], ions = max(top[i], x), ions + 1
    return top, ions


def lost(a, b):
    """indices of a's own list without any member in b's"""
    have = set().union(*(ms for _, _, ms in b["own"])) if b["own"] else set()
    return [i for i, (_, _, ms) in enumerate(a["own"]) if not ms & have]


def ratio(d, arm, run, seeds, level):
    v = [(d[arm, s, run]["at"][level][0], d["base", s, run]["at"][level][0]) for s in seeds]
    return med([x / y if y else np.nan for x, y in v])


def main(runs, arms, seeds):
    d = {(a, s, r): load(at(a, s, r)) for a in arms for s in seeds for r in runs}
    print("own-1% groups / ARATH; depth at 5% / ARATH there; seeds in order")
    for r in runs:
        for a in arms:
            print(f"  {r:18} {a:5} " + "  ".join(f"{x['n']}/{x['arath']} {x['depth']}/{x['arath5']}" + (f" mixed {x['mixed']}" if x["mixed"] else "") for x in (d[a, s, r] for s in seeds)))
    print("\nratio to base, median over seeds; [depth at 5% per run] median | own 1%: median | pooled own-1% estimate per seed (95%), median")
    result = {}
    for a in arms:
        depth = [med([d[a, s, r]["depth"] / d["base", s, r]["depth"] for s in seeds]) for r in runs]
        own = [med([d[a, s, r]["n"] / d["base", s, r]["n"] for s in seeds]) for r in runs]
        e = [R.estimate([k for r in runs for k, _, _ in d[a, s, r]["own"]]) for s in seeds]
        two = [ratio(d, a, r, seeds, 0.02) for r in runs]
        result[a] = (med(depth), min(depth), med([x[0] for x in e]), med(two), min(two))
        print(f"  {a:5} [{' '.join(f'{x:.3f}' for x in depth)}] {med(depth):.3f} | {med(own):.3f} (lowest {min(own):.3f}) | " + "  ".join(f"{x[0]:.2%} ({x[1]:.2%}-{x[2]:.2%})" for x in e) + f"; {result[a][2]:.2%}")
    print("\ndepth / ARATH there, at " + ", ".join(f"{x:.1%}" for x in LEVELS) + "; one line per seed")
    for r in runs:
        for a in arms:
            for s in seeds:
                print(f"  {r:18} {a:5} seed {s} " + "  ".join(f"{n}/{k}" for n, k in d[a, s, r]["at"].values()))
    print("\nratio to base at the same levels: median over runs (lowest run)")
    for a in arms:
        v = [[ratio(d, a, r, seeds, x) for r in runs] for x in LEVELS]
        print(f"  {a:5} " + "  ".join(f"{med(x):.3f} ({min(x):.3f})" for x in v))
    print("\nper arm, medians over runs and seeds: features kept; quantified ions of own-1% groups; base groups lost, their intensity rank; new groups; seconds; GB")
    for a in arms:
        v = []
        for r in runs:
            for s in seeds:
                b, x = d["base", s, r], d[a, s, r]
                other = d["base", seeds[(seeds.index(s) + 1) % len(seeds)], r] if a == "base" else x
                top, _ = intensity(at("base", s, r), b["own"])
                rank = np.argsort(np.argsort(-top)) / max(len(top) - 1, 1)
                gone = lost(b, other)
                t = Path(f"{at(a, s, r)}.time").read_text().split() if Path(f"{at(a, s, r)}.time").exists() else ["nan", "", "nan"]
                with open(f"{at(a, s, r)}.features.tsv") as fh:
                    rows = sum(1 for _ in fh) - 1
                v.append([rows, intensity(at(a, s, r), x["own"])[1], len(gone) / b["n"], med(rank[gone]) if gone else np.nan, len(lost(other, b)) / b["n"], float(t[0]), float(t[2]) / 1048576])
        m = np.nanmedian(np.array(v), axis=0)
        print(f"  {a:5} {m[0]:.0f}; {m[1]:.0f}; {m[2]:.1%}, rank {m[3]:.0%}; {m[4]:.1%}; {m[5]:.0f} s; {m[6]:.1f} GB" + ("   <- lost and new: against the next seed of base" if a == "base" else ""))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["seen"]:
        run = "A_Sample_Alpha_01"
        if not Path(f"{at('t100', 0, run)}.ok").exists():
            sys.exit("t100 of A Alpha_01 is linked from the control first")
        main([run], ["base", "t100"], (0,))
        sys.exit()
    res = main(RUNS, ARMS, SEEDS)
    allowed = {a: x for a, x in res.items() if a != "base" and x[2] <= 0.015}
    if not allowed:
        sys.exit("\nCHOICE: none, every arm is above 1.5%")

    def choose(k):
        best = max(allowed, key=lambda a: allowed[a][k])
        return "t100" if "t100" in allowed and allowed["t100"][k] >= 0.98 * allowed[best][k] else best
    one, two = choose(0), choose(3)
    first = res[one][0] >= 1.10 and res[one][1] > 1
    print(f"\nROUTE 1 (5%): {one}, median {res[one][0]:.3f} (at least 1.10), lowest run {res[one][1]:.3f} (above 1): {'PASS' if first else 'FAIL'}")
    if not first:
        second = res[two][3] >= 1.10 and res[two][4] > 1 and res[two][0] >= 0.97
        print(f"ROUTE 2 (2%): {two}, median {res[two][3]:.3f} (at least 1.10), lowest run {res[two][4]:.3f} (above 1), median at 5% {res[two][0]:.3f} (at least 0.97): "
              f"{'PASS, one confirmation allowed' if second else 'FAIL'}")
    print("\nbase by --raw against base by table: own 1%, depth at 5%, where the --raw search exists")
    for r in RUNS:
        for s in SEEDS:
            if Path(f"{at(None, s, r, RAW)}.ok").exists():
                x, y = load(at(None, s, r, RAW)), load(at("base", s, r))
                print(f"  {r} seed {s}: raw {x['n']}, table {y['n']} ({y['n'] / x['n']:.3f}); depth {x['depth']}, {y['depth']} ({y['depth'] / x['depth']:.3f})")
