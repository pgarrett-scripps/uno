"""uv run --no-project --python 3.13 --with pytest --with numpy --with polars --with scipy pytest tools/rt_curve/test_judge.py

Only finished old searches and invented numbers: no new search is read."""
from copy import deepcopy

import judge as J
import pytest


@pytest.fixture(scope="module")
def old():
    return {(k, a, r, s): J.load("old", k, a, r, s) for k, a, r in J.X.ROUND for s in J.S}


def fails(m):
    return sorted({k for k, _, ok in m if not ok})


def change(d, keep, **factor):
    d = deepcopy(d)
    for key, x in d.items():
        if keep(*key):
            for f, v in factor.items():
                x[f] = v(x[f]) if callable(v) else int(x[f] * v)
    return d


def cured(old):
    """every C base search like the t100 search of the same run and seed"""
    d = deepcopy(old)
    for k, a, r, s in d:
        if (k, a) == ("C", "base"):
            d[k, a, r, s] = dict(old["C", "t100", r, s])
    return d


def test_old_counts_are_those_of_the_design(old):
    m, best, _, table = J.marks(old, old)
    text = " ".join(t for _, t, _ in m)
    assert "C19 base, bad searches 27 -> 27" in text and "B, bad searches 5 -> 5, at most 7" in text and "C19 t100, bad searches 0 -> 0" in text
    assert len(J.C19) == 19 and len(J.X.UNITS) == 36 and len(J.X.ROUND) == 96 and all(best.values())
    assert sum(table.values()) == 57 and table[True, True] == 27 and table[False, True] == 0


def test_no_change_fails_only_the_two_marks_that_ask_for_gain(old):
    assert fails(J.marks(old, old)[0]) == [1, 2]


def test_cured_runs_pass(old):
    assert fails(J.marks(old, cured(old))[0]) == []


def test_each_harm_mark_fails_alone(old):
    good, c19, a = cured(old), set(J.C19), "A"
    cases = {
        4: [change(good, lambda k, b, r, s: (k, b) == ("C", "t100") and r in c19, n=.95), change(good, lambda k, b, r, s: (k, b) == (a, "t100"), d5=.94)],
        5: [change(good, lambda k, b, r, s: (k, b) == (a, "base"), n=.94), change(good, lambda k, b, r, s: k == "B", d2=.96),
            change(good, lambda k, b, r, s: k == "B" and J.LOAD[r] == "200pg", d5=.89), change(good, lambda k, b, r, s: r == "biosaur2.faims_LUM2_05433_VG", d5=.94)],
        6: [change(good, lambda k, b, r, s: k == "B", false=lambda x: x * 1.3), change(good, lambda k, b, r, s: (k, b) == ("C", "base"), false=lambda x: x * 2),
            change(good, lambda k, b, r, s: (k, b) == (a, "t100"), false=lambda x: x * 1.4)],
    }
    for mark, ds in cases.items():
        for i, d in enumerate(ds):
            assert fails(J.marks(old, d)[0]) == [mark], (mark, i)


def test_bad_and_spoiled_searches_at_the_limits(old):
    _, best, _, _ = J.marks(old, old)
    good = cured(old)
    was_good = [(r, s) for r in J.C19 for s in J.S if old["C", "base", r, s]["n"] >= best["C", r] / 2]
    was_bad = [(r, s) for r in J.C19 for s in J.S if old["C", "base", r, s]["n"] < best["C", r] / 2]
    assert (len(was_good), len(was_bad)) == (30, 27)

    def poor(which, arm="base"):
        d = deepcopy(good)
        for r, s in which:
            d["C", arm, r, s]["n"] = 10
        return {t: ok for _, t, ok in J.marks(old, d)[0]}
    count = lambda t, words: next(ok for k, ok in t.items() if words in k)  # noqa: E731
    assert count(poor(was_bad[:9]), "a third") and not count(poor(was_bad[:10]), "a third")
    assert count(poor(was_good[:4]), "C19 base, good searches spoiled 4") and not count(poor(was_good[:5]), "C19 base, good searches spoiled 5")
    assert count(poor(was_good[:2], "t100"), "C19 t100, bad") and not count(poor(was_good[:3], "t100"), "C19 t100, bad")
    d = deepcopy(good)
    d["A", "base", J.X.RUNS_A[0], 1]["n"] = 10
    assert 3 in fails(J.marks(old, d)[0])


def test_zero_ratios_and_exactly_half():
    assert (J.ratio(0, 0), J.ratio(7, 0), J.ratio(0, 5)) == (1, 7, 0)


def test_old_medians_of_zero_are_listed(old):
    zeros = J.marks(old, cured(old))[2]
    assert len(zeros) == 2 and all("d5" in z for z in zeros)  # B05 and D02


def test_an_empty_list_stops_the_judge(old):
    with pytest.raises(AssertionError):
        J.marks(old, change(old, lambda k, b, r, s: k == "A", n=0, false=0))


def test_shared_peptides():
    assert len(J.sharers(J.X.INP["fasta"], "_YEAST", "_HUMAN", 1)) == 836  # the number of the earlier calibration check
    assert not J.sharers(J.X.E / "instruments/entrapment.fasta", "_ARATH", "_HUMAN", 0)
