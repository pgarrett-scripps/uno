#!/usr/bin/env python3
"""judge.py freeze | verify | smoke | round: the marks of notes/2026-12-28-rt-curve-fix.md with amendment 1

Depths, own-1% counts and estimates: evaluate.load and report.estimate for C and A, harm.depths for B, unchanged.
Ratio of a run or unit = median over seeds 0-2 of the new searches / the same of the old ones (0/0 = 1, x/0 = x/1, listed).
Total = sum over runs and seeds, new / old. Bad = own-1% groups under half of R, the best of the OLD searches of the run
(base and t100; B: the three base searches). No seed is chosen anywhere."""
import hashlib
import json
import re
import statistics as st
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOLS = Path.home() / "Repos/uno-instruments/tools"
sys.path[:0] = [str(HERE), str(TOOLS / "feature_cut"), str(TOOLS / "instruments")]
import evaluate as V  # noqa: E402
import harm as H  # noqa: E402
import report as R  # noqa: E402
import run as X  # noqa: E402

S, FROZEN = X.SEEDS, HERE / "frozen.json"
STEP1 = {f"TechAE_{r}" for r in ("D01", "A05", "E04", "B04", "C02", "C04")}
C19 = [r for r in X.RUNS_C if r not in STEP1]
LOAD = {u: H.FILES[u.split(".", 1)[1]]["load"] for u in X.UNITS}
DB = H.INP["n_human"] / H.INP["n_yeast"]
FAIMS = [u for u in X.UNITS if "faims" in u]
med = st.median


def old_base(kind, arm, name, s):
    if kind == "C":
        return X.F / f"pxd030780/search/{arm}/seed{s}/{name}"
    return V.at(arm, s, f"{name}") if kind == "A" else X.F / f"harm/search/{arm}.{name}.{s}.tsv"


def new_base(kind, arm, name, s):
    return X.OUT / f"search/{kind}/{arm}/seed{s}/{name}"


def tidy(kind, x):
    if kind == "B":
        return dict(n=x["human"] + x["yeast"], false=x["yeast"], human=x["human"], d2=x[0.02], d5=x[0.05])
    return dict(n=x["n"], false=x["arath"], d2=x["at"][0.02][0], d5=x["depth"])


def load(which, kind, arm, name, s):
    if kind != "B":
        return tidy(kind, V.load((old_base if which == "old" else new_base)(kind, arm, name, s)))
    if which == "old":
        return tidy(kind, H.depths(arm, *name.split(".", 1), s))
    p = new_base(kind, arm, name, s)
    if not Path(f"{p}.ok").exists():
        sys.exit(f"missing: {p}")
    keep, H.OUT = H.OUT, X.OUT / "as_harm"  # harm.depths reads OUT/search/ARM.INPUT.DATASET.SEED.tsv
    try:
        link = H.OUT / f"search/{arm}.{name}.{s}.tsv"
        link.parent.mkdir(parents=True, exist_ok=True)
        if not link.exists():
            link.symlink_to(f"{p}.proteins.tsv")
        return tidy(kind, H.depths(arm, *name.split(".", 1), s))
    finally:
        H.OUT = keep


def ratio(a, b):
    return 1.0 if a == b == 0 else a / max(b, 1)


def marks(old, new):
    """old, new: {(set, arm, name, seed): numbers}. Returns [(mark, text, passed)], the reference counts and the listed zeros"""
    zeros = []
    names = {"C": X.RUNS_C, "A": X.RUNS_A, "B": X.UNITS}
    best = {(k, r): max(old[k, a, r, s]["n"] for a in (("base",) if k == "B" else ("base", "t100")) for s in S) for k, v in names.items() for r in v}
    is_bad = lambda d, k, a, r, s: d[k, a, r, s]["n"] < best[k, r] / 2  # noqa: E731

    def bad(d, k, a, rs):
        return sum(is_bad(d, k, a, r, s) for r in rs if best[k, r] for s in S)

    def spoiled(k, a, rs):
        return sum(is_bad(new, k, a, r, s) and not is_bad(old, k, a, r, s) for r in rs if best[k, r] for s in S)

    def ratios(k, a, rs, what):
        out = []
        for r in rs:
            x, y = (med(d[k, a, r, s][what] for s in S) for d in (new, old))
            if y == 0:
                zeros.append(f"{k} {a} {r} {what}: {x:.0f}/{y:.0f}")
            out.append(ratio(x, y))
        return out

    total = lambda k, a, rs, what: ratio(*(sum(d[k, a, r, s][what] for r in rs for s in S) for d in (new, old)))  # noqa: E731

    def error(d, k, a, rs):
        v = []
        for s in S:
            n, f = (sum(d[k, a, r, s][x] for r in rs) for x in ("n", "false"))
            assert n, f"no groups at all: {k} {a} seed {s}"
            v.append(f * DB / (n - f) if k == "B" else f * V.FACTOR / n)
        return med(v)

    m = []
    add = lambda k, text, ok: m.append((k, text, bool(ok)))  # noqa: E731
    o, n = bad(old, "C", "base", C19), bad(new, "C", "base", C19)
    add(1, f"C19 base, bad searches {o} -> {n}, at most a third of the old", 3 * n <= o)
    v = ratios("C", "base", C19, "d5")
    add(2, f"C19 base, depth at 5%: median ratio {med(v):.3f}, at least 1.10", med(v) >= 1.10)
    add(2, f"C19 base, depth at 5%: {sum(x >= .9 for x in v)} of 19 runs at least 0.90, needs 15", sum(x >= .9 for x in v) >= 15)
    n = spoiled("C", "base", C19)
    add(3, f"C19 base, good searches spoiled {n}, at most 4", n <= 4)
    n = spoiled("A", "base", X.RUNS_A)
    add(3, f"A base, good searches spoiled {n}, at most 0", n == 0)
    for what, label in (("n", "own 1%"), ("d5", "depth at 5%")):
        x = med(ratios("C", "t100", C19, what))
        add(4, f"C19 t100, {label}: median ratio {x:.3f}, at least 0.97", x >= .97)
        x = total("A", "t100", X.RUNS_A, what)
        add(4, f"A t100, {label}: total {x:.3f}, at least 0.95", x >= .95)
    n = bad(new, "C", "t100", C19)
    add(4, f"C19 t100, bad searches {bad(old, 'C', 't100', C19)} -> {n}, at most 2", n <= 2)
    for what, label in (("n", "own 1%"), ("d5", "depth at 5%")):
        x = total("A", "base", X.RUNS_A, what)
        add(5, f"A base, {label}: total {x:.3f}, at least 0.95", x >= .95)
    for what, label in (("d2", "depth at 2%"), ("d5", "depth at 5%")):
        x = med(ratios("B", "base", X.UNITS, what))
        add(5, f"B, {label}: median ratio of 36 units {x:.3f}, at least 0.97", x >= .97)
    for g in dict.fromkeys(LOAD.values()):
        x, limit = total("B", "base", [u for u in X.UNITS if LOAD[u] == g], "d5"), .90 if g == "200pg" else .95
        add(5, f"B {g}, depth at 5%: total {x:.3f}, at least {limit:.2f}", x >= limit)
    o, n = bad(old, "B", "base", X.UNITS), bad(new, "B", "base", X.UNITS)
    add(5, f"B, bad searches {o} -> {n}, at most {o + 2}", n <= o + 2)
    for u, x in zip(FAIMS, ratios("B", "base", FAIMS, "d5")):
        add(5, f"{u}, depth at 5%: {x:.3f}, at least 0.95", x >= .95)
    for k, rs, label in (("C", C19, "C19"), ("A", X.RUNS_A, "A")):
        for a in ("base", "t100"):
            x = error(new, k, a, rs)
            add(6, f"{label} {a}, own-1% estimate {error(old, k, a, rs):.3%} -> {x:.3%}, at most 1.5%", x <= .015)
    o, n = error(old, "B", "base", X.UNITS), error(new, "B", "base", X.UNITS)
    add(6, f"B, own-1% estimate {o:.3%} -> {n:.3%}, at most 1.20 x old = {1.2 * o:.3%}", n <= 1.2 * o)
    table = Counter((is_bad(old, "C", "base", r, s), is_bad(new, "C", "base", r, s)) for r in C19 if best["C", r] for s in S)
    return m, best, list(dict.fromkeys(zeros)), table


def sharers(fasta, tag, others, missed):
    """entries of `tag` that share a peptide of 7-30 residues (I = L, up to `missed` missed cleavages, 0 or 1) with
    an entry of `others`. With 1 this is the lead's testc_check.py, which gave the 836 yeast proteins reported before. uno
    searches with 0, and make_fasta.py cut the shared peptides out of Arabidopsis: there nothing is left with 0."""
    from make_fasta import digest, fold, read, used

    def peptides(s):
        p = [fold(x) for x in digest(s) if x]
        return {x for i in range(len(p)) for x in (p[i], "".join(p[i:i + 1 + missed])) if used(x)}
    peps = [(h.split()[0], peptides(s)) for h, s in read(fasta)]
    seen = set().union(*(p for h, p in peps if h.endswith(others)))
    return {h.lstrip(">") for h, p in peps if h.endswith(tag) and p & seen}


def false_groups(base, tag, share):
    """false groups of the own-1% list: all, and without those that hold an entry sharing a peptide"""
    a = [p["group_members"].split(";") for p in R.table(base) if p["decoy"] == "0" and float(p["q_value"]) <= .01]
    a = [g for g in a if all(x.endswith(tag) for x in g)]
    return len(a), sum(not share & set(g) for g in a)


def spread(d, k, a, rs):
    v = [[d[k, a, r, s]["n"] for s in S] for r in rs]
    return med(st.stdev(x) / max(st.mean(x), 1) for x in v)


def entries():
    old = [old_base(k, a, r, s) for k, a, r in X.ROUND for s in S]
    return [X.UNO, HERE / "run.py", HERE / "judge.py", HERE / "test_judge.py", HERE / "bundled.toml", *(TOOLS / f"feature_cut/{f}.py" for f in ("evaluate", "harm")), *(TOOLS / f"instruments/{f}.py" for f in ("report", "make_fasta")),
            X.E / "instruments/entrapment.fasta", *(Path(X.INP[k]) for k in ("fasta", "config", "rt_model")), *dict.fromkeys(X.inputs(k, a, r, s)[0] for k, a, r in X.ROUND for s in S),
            *(p if str(p).endswith(".tsv") else Path(f"{p}.proteins.tsv") for p in old)]


def sha(p):
    with open(p, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def hashes():
    with ThreadPoolExecutor(4) as pool:
        e = entries()
        return dict(zip((str(p).replace(str(Path.home()), "~") for p in e), pool.map(sha, e)))


def verify():
    was, now = json.loads(FROZEN.read_text()), hashes()
    if was != now:
        sys.exit("changed since the freeze: " + ", ".join(sorted(k for k in was.keys() | now.keys() if was.get(k) != now.get(k))[:9]))
    print(len(now), "frozen files unchanged")


def smoke():
    n = {True: 0, False: 0}
    print("run (its diagnosed table): own-1% groups old > new, depth at 5% old > new, seeds 0-2; bad = under half of R")
    for k, a, r in X.SMOKE:
        o, w = ([load(x, k, a, r, s) for s in S] for x in ("old", "new"))
        top = max(load("old", k, b, r, s)["n"] for b in (("base",) if k == "B" else ("base", "t100")) for s in S)
        both = [(x["n"] < top / 2, y["n"] < top / 2) for x, y in zip(o, w)]
        n[True] += sum(x for x, _ in both)
        n[False] += sum(x and y for x, y in both)
        cover = [re.findall(r"min, (\d+)% of the anchors", Path(f"{new_base(k, a, r, s)}.log").read_text())[-1] for s in S]
        print(f"  {r:22} {a:4} R {top}: " + "  ".join(f"{x['n']}>{y['n']}" + (" bad" if b else "") + (" STILL BAD" if b and c else " SPOILED" if c else "") for x, y, (b, c) in zip(o, w, both)) +
              " | " + "  ".join(f"{x['d5']}>{y['d5']}" for x, y in zip(o, w)) + f" | false groups {sum(x['false'] for x in o)}>{sum(x['false'] for x in w)} | curve covers {', '.join(cover)}%")
    print(f"\nSMOKE TEST: {n[False]} of {n[True]} bad searches stay bad: {'STOP' if 2 * n[False] > n[True] else 'go on'}")


def round_():
    verify()
    old, new = ({(k, a, r, s): load(x, k, a, r, s) for k, a, r in X.ROUND for s in S} for x in ("old", "new"))
    m, best, zeros, table = marks(old, new)
    print("set arm run: R | own-1% groups old > new per seed (b = bad) | false | depth at 5% | curve covers, % of anchors (new)")
    for k, a, r in X.ROUND:
        t = best[k, r] / 2
        p = [(old[k, a, r, s], new[k, a, r, s]) for s in S]
        cover = [(re.findall(r"min, (\d+)% of the anchors", Path(f"{new_base(k, a, r, s)}.log").read_text()) or ["?"])[-1] for s in S]
        b = lambda x: "b" if x["n"] < t else ""  # noqa: E731, B023
        print(f"  {k} {a:4} {r:29}{'*' if r in STEP1 else ' '} {best[k, r]:5} | " + "  ".join(f"{x['n']}{b(x)}>{y['n']}{b(y)}" for x, y in p) + " | " + " ".join(f"{x['false']}>{y['false']}" for x, y in p) +
              " | " + "  ".join(f"{x['d5']}>{y['d5']}" for x, y in p) + f" | {' '.join(cover)}")
    print("  * run used in step 1, not judged in C19\n\nC19 base, searches: old good & new good, good & bad, bad & good, bad & bad: " + ", ".join(str(table[x]) for x in ((False, False), (False, True), (True, False), (True, True))))
    print("references of 0, left out of the counts:", [k for k, v in best.items() if not v] or "none", "\nold median 0, ratio taken as x/1:", zeros or "none")
    print("\nnew base against t100, C19 and A: median over runs of the ratio of seed medians, own 1%, depth at 5%")
    for k, rs in (("C", C19), ("A", X.RUNS_A)):
        for d, label in ((old, "old t100"), (new, "new t100")):
            v = [[ratio(med(new[k, "base", r, s][w] for s in S), med(d[k, "t100", r, s][w] for s in S)) for r in rs] for w in ("n", "d5")]
            print(f"  {k} new base / {label}: {med(v[0]):.3f}, {med(v[1]):.3f} (lowest run {min(v[0]):.3f}, {min(v[1]):.3f})")
    print("\nspread between seeds (SD / mean of own-1% groups, median over runs) old > new; median seconds old > new (machine shared, not a timing)")
    for k, a, rs in (("C", "base", C19), ("C", "t100", C19), ("A", "base", X.RUNS_A), ("A", "t100", X.RUNS_A), ("B", "base", X.UNITS)):
        sec = [med(float(Path(f"{str(f(k, a, r, s)).removesuffix('.tsv')}.time").read_text().split()[0]) for r in rs for s in S) for f in (old_base, new_base)]
        print(f"  {k} {a:4} {spread(old, k, a, rs):.1%} > {spread(new, k, a, rs):.1%}; {sec[0]:.0f} > {sec[1]:.0f} s")
    print("\nfalse groups at own 1%, all runs and seeds, old > new: all; without groups holding a protein that shares a tryptic peptide with human")
    share = {"CA": sharers(X.E / "instruments/entrapment.fasta", "_ARATH", "_HUMAN", 0), "B": sharers(X.INP["fasta"], "_YEAST", "_HUMAN", 1)}
    for k, a, rs in (("C", "base", C19), ("C", "t100", C19), ("A", "base", X.RUNS_A), ("A", "t100", X.RUNS_A), ("B", "base", X.UNITS)):
        out = []
        for f in (old_base, new_base):
            v = [false_groups(p if (p := str(f(k, a, r, s))).endswith(".tsv") else f"{p}.proteins.tsv", "_YEAST" if k == "B" else "_ARATH", share["B" if k == "B" else "CA"]) for r in rs for s in S]
            out.append([sum(x) for x in zip(*v)])
        print(f"  {k} {a:4} {out[0][0]} > {out[1][0]}; {out[0][1]} > {out[1][1]}")
    rest = [u for u in X.UNITS if u != "koth.astral_200pg_rep1"]
    v = [[ratio(med(new["B", "base", u, s][w] for s in S), med(old["B", "base", u, s][w] for s in S)) for u in rest] for w in ("d2", "d5")]
    low = [ratio(*(sum(d["B", "base", u, s]["d5"] for u in rest if LOAD[u] == "200pg" for s in S) for d in (new, old)))]
    print(f"\nB without 200pg_rep1 koth (used in step 1): median ratio at 2% {med(v[0]):.3f}, at 5% {med(v[1]):.3f}; 200 pg total at 5% {low[0]:.3f}")
    print("\nMARKS")
    for k, text, ok in m:
        print(f"  {k} {'pass' if ok else 'FAIL'}  {text}")
    failed = sorted({k for k, _, ok in m if not ok})
    print("\nVERDICT:", "PASS, all six marks" if not failed else f"FAIL on mark {', '.join(map(str, failed))}")


def freeze():
    with open(FROZEN, "x") as fh:
        json.dump(hashes(), fh, indent=1)
    print(len(entries()), "files", sha(FROZEN))


if __name__ == "__main__":
    {"freeze": freeze, "verify": verify, "smoke": smoke, "round": round_}[sys.argv[1]]()
