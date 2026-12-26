#!/usr/bin/env python3
"""test_auto.py: auto.py on made-up tables written in uno's format, read through the same functions as the real ones."""
import contextlib
import io
import tempfile
from pathlib import Path

import auto as T

COLS = ["accession", "decoy", "n_group_members", "group_members", "observed_peptides", "theoretical_peptides", "coverage", "binomial_score", "mean_rt_diff", "q_value"]
FA = 1 + 1 / 0.4813


def write(path, n1, n5, tag, wrong=()):
    """n1 target groups at q 0.005, n5 more at 0.03, 5 at 0.5, a decoy; ranks in `wrong` get the species `tag`"""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        print(*COLS, sep="\t", file=fh)
        for i in range(n1 + n5 + 5):
            name = f"sp|P{i}|P{i}_{tag if i in wrong else 'HUMAN'}"
            print(name, 0, 1, name, 1, 1, 1, 1000 - i, 0, 0.005 if i < n1 else 0.03 if i < n1 + n5 else 0.5, sep="\t", file=fh)
        print("decoy", 1, 1, "decoy", 1, 1, 1, 0, 0, 0.001, sep="\t", file=fh)


def world(root, size):
    """size(set, unit, cut, seed) -> n1, n5, wrong ranks"""
    T.V.ROOT, T.H.OUT, T.PXD = root / "A", root / "B", root / "C"
    for s in T.SEEDS:
        for name, runs, arms, at in (("A", T.V.RUNS, T.FOUR, lambda a, s, r: T.V.at(a, s, r, T.V.ROOT)), ("C", T.PXD_RUNS, T.TWO, lambda a, s, r: T.PXD / f"search/{a}/seed{s}/{r}")):
            for r in runs + ([T.SHOWN] if name == "A" and s == 0 else []):
                for a in T.TWO if r == T.SHOWN else arms:
                    base = at(a, s, r)
                    write(Path(f"{base}.proteins.tsv"), *size(name, r, a, s)[:2], "ARATH", size(name, r, a, s)[2])
                    Path(f"{base}.ok").touch()
        for k in T.H.INPUTS:
            for n in T.H.FILES:
                for a in T.TWO:
                    x = size("B", (k, n), a, s)
                    write(T.H.OUT / f"search/{a}.{k}.{n}.{s}.tsv", x[0], x[1], "YEAST", x[2])


def run(size):
    with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()) as out:
        world(Path(t), size)
        sets, shown = T.read()
        passed, res = T.judge(sets, shown)
    return passed, res, sets, out.getvalue()


# 1. the reader: levels, decoys, depth and estimate by hand
with tempfile.TemporaryDirectory() as t:
    write(Path(t) / "x.proteins.tsv", 100, 20, "ARATH", {50, 110, 111, 112, 113, 114, 115})
    Path(t, "x.ok").touch()
    d = T.long_run(Path(t) / "x")
assert d["own"] == {0.01: 100, 0.05: 120} and (d["n1"], d["false"], d["total"]) == (100, 1, 100), d
assert d["d2"] == 50, d       # 1 x 3.078 / 110 = 2.8%
assert d["d5"] == 110, d                                                  # 2 x 3.078 / 111 = 5.5%

# 2. choice: ties to more features, an empty list only when all are empty
rec = lambda *n: {a: {"own": {0.01: x}} for a, x in zip(T.FOUR, n)}
assert T.choose(rec(5, 7, 7, 7), 0.01) == "t200" and T.choose(rec(7, 7, 7, 7), 0.01) == "base"
assert T.choose(rec(0, 0, 0, 1), 0.01) == "t50" and T.choose(rec(0, 0, 0, 0), 0.01) == "base"

# 3. seed shift: t100 is longer only in seed 0, so it is chosen there and reported in seed 1
u = {(a, s): {"own": {0.01: 200 if (a, s) == ("t100", 0) else 100, 0.05: 100}} for a in T.TWO for s in T.SEEDS}
p = T.policies(T.TWO)
assert [p["R1"](u, s) for s in T.SEEDS] == [[("base", 0)], [("t100", 1)], [("base", 2)]]
assert [p["R1 same seed"](u, s) for s in T.SEEDS] == [[("t100", 0)], [("base", 1)], [("base", 2)]]
assert [p["R2"](u, s) for s in T.SEEDS] == [[("base", s)] for s in T.SEEDS]

# 4. whole judge: t100 helps long runs, base is better on short ones -> both pass, R1
def good(name, unit, cut, seed):
    n = {"base": 200, "t200": 250, "t100": 300, "t50": 220}[cut] if name != "B" else {"base": 200, "t100": 150}[cut]
    return n, 20, {n - 1}


passed, res, sets, text = run(good)
e = res["A", "R1"][1]
assert abs(e - FA / 300) < 1e-12, e
assert abs(res["B", "R1"][1] - 20647 / 6066 / 199) < 1e-12
assert all(passed.values()) and "VERDICT: PASS, R1" in text and "ZERO CASES" in text and "\n  none" in text, text[-2500:]
assert res["B", "always t100"][0]["d5"]["koth", T.FAIMS] < 0.95
assert abs(res["C", "random"][0]["n1"]["TechAE_A01"] - 250 / 300) < 1e-12

assert [T.quotient(*x) for x in ((0, 0), (7, 0), (0, 4), (3, 4))] == [1, 7, 0, 0.75]


# 5. an empty base list: listed, not chosen; an empty reference counts as 1, both empty is no change
def empty(name, unit, cut, seed):
    if name == "C" and unit == "TechAE_B01" and cut == "base":
        return 0, 0, ()
    if name == "B" and unit == ("koth", "astral_200pg_rep1") and cut == "base":
        return 0, 0, ()
    if name == "B" and unit == ("koth", "astral_200pg_rep2"):
        return 0, 0, set(range(5))
    return good(name, unit, cut, seed)


passed, res, sets, text = run(empty)
assert "C TechAE_B01 base seed 0: 0 groups at uno's q <= 1%" in text
assert "B koth astral_200pg_rep1 reference base seed 2: own 1% is 0" in text
assert res["C", "R1"][0]["n1"]["TechAE_B01"] == 1 and res["C", "always base"][0]["n1"]["TechAE_B01"] == 0
assert res["B", "R1"][0]["n1"]["koth", "astral_200pg_rep1"] == 149     # 149 human / 1
assert res["B", "R1"][0]["d5"]["koth", "astral_200pg_rep2"] == 1 == res["B", "always t100"][0]["n1"]["koth", "astral_200pg_rep2"]

# 6. each mark can fail on its own
def bad(which):
    def size(name, unit, cut, seed):
        n1, n5, wrong = good(name, unit, cut, seed)
        if which == 1 and name == "C":                                    # longest list is base's, but its ranking is worse
            return (305, 20, set(range(305, 330))) if cut == "base" else (300, 20, {299})
        if which == 2 and name == "B" and unit[1].startswith("astral_1ng"):  # t100 longer at uno's q, worse depth
            return (200, 20, {199}) if cut == "base" else (230, 20, set(range(100, 120)))
        if which == 3 and name == "B" and unit == ("biosaur2", T.FAIMS):
            return (200, 20, {199}) if cut == "base" else (230, 20, set(range(100, 120)))
        if which == 4 and name == "A" and cut == "t100":
            return 300, 20, {290, 291, 292}
        few = {5: T.V.RUNS[:2], 6: T.V.RUNS[:1], 7: T.PXD_RUNS[:6], 8: T.PXD_RUNS[:5]}.get(which, ())
        if unit in few:                                                   # base has the longer lists, false groups right below its 1% line
            return (301, 70, set(range(301, 376))) if cut == "base" else (300, 60, {299})
        return n1, n5, wrong
    return size


for i in (1, 2, 3, 4, 5, 7):
    passed, res, sets, text = run(bad(i))
    line = next(x for x in text.splitlines() if x.startswith("  R1: mark"))
    assert f"mark {min(i, 5)} FAIL" in line and not passed["R1"] and "VERDICT: FAIL" in text, (i, line)
    print(i, line.strip())
for i in (6, 8):                                                          # one run fewer below 0.90: mark 5 holds
    line = next(x for x in run(bad(i))[3].splitlines() if x.startswith("  R1: mark"))
    print(i, line.strip())
    assert "mark 5 pass" in line
print("all tests pass")
