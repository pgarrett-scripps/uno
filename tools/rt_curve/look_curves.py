#!/usr/bin/env python3
"""look_curves.py check | table: questions 1 and 2 (R1-R4 of look.md) on the saved anchors of set B

check: the port gives the saved old curve knot by knot, and the new curve's range, share and inlier count of the round's logs.
table: distance of each curve to two references over the anchors.
 ref A = curve of the best stage of the unit's best old search (it grew out of an old first curve, so it favours the old one)
 ref B = no curve at all: the anchors of proteins in the own-1% lists of BOTH the best old and the best new search of the unit;
         a curve is better if more of them lie within 0.3 min of it (random matches count the same for every curve)"""
import csv
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

import curves as K
import run as X

D = X.OUT / "look_diag"
csv.field_size_limit(10**9)


def anchors(d):
    with open(next((d / "diag").glob("*.anchors.tsv"))) as fh:
        r = list(csv.DictReader(fh, delimiter="\t"))
    return np.array([float(a["predicted"]) for a in r]), np.array([float(a["observed"]) for a in r]), [set(a["proteins"].split(";")) for a in r]


def knots(path):
    k = np.array([[float(v) for v in t.split("\t")] for t in path.read_text().splitlines() if t and t[0] != "#"])
    return k[:, 0], k[:, 1]


def rng(unit):
    v = pl.read_csv(X.inputs("B", "base", unit, 0)[0], separator="\t", columns=["rtApex"])["rtApex"]
    return v.min(), v.max()


def check(u):
    out, r = [], rng(u)
    for s in X.SEEDS:
        d = D / f"{u}.{s}"
        if not (d / "ok").exists():
            out.append(f"{u} {s}: left out, table differs or not finished")
            continue
        x, y, _ = anchors(d)
        saved = knots(next((d / "diag").glob("*.curve.first.tsv")))
        cal, _ = K.today(x, y, s)
        old = len(cal[0]) == len(saved[0]) and np.allclose(cal, saved, rtol=0, atol=1e-6)
        cal, inl = K.bent(x, y, s, r)
        lo, hi = x[inl].min(), x[inl].max()
        got = (f"{K.at(cal, lo):.1f}", f"{K.at(cal, hi):.1f}", f"{100 * np.mean((x >= lo) & (x <= hi)):.0f}", str(len(inl)))
        text = Path(f"{X.OUT}/search/B/base/seed{s}/{u}.log").read_text()
        want = re.search(r"fitted from ([\d.-]+) to ([\d.-]+) min, (\d+)% of the anchors", text).groups() + re.search(r"RT calibration: (\d+) RANSAC", text).groups()
        out.append(f"{u} {s}: old curve {'same' if old else 'DIFFERS'}; new curve {'same' if got == want else f'DIFFERS {got} log {want}'}")
    return out


VARIANTS = {
    "today": lambda x, y, s, r: K.today(x, y, s)[0],
    "today+ends": lambda x, y, s, r: K.sloped(K.today(x, y, s)[0], *r),
    "all": lambda x, y, s, r: K.bent(x, y, s, r)[0],
    "all flat": lambda x, y, s, r: K.bent(x, y, s, r, ends=False)[0],
    "last": lambda x, y, s, r: K.bent(x, y, s, r, pool="last")[0],
    "last flat": lambda x, y, s, r: K.bent(x, y, s, r, pool="last", ends=False)[0],
    "start 0.3": lambda x, y, s, r: K.bent(x, y, s, r, start=0.3, steps=(0.3,))[0]}


def own(path):
    with open(path) as fh:
        return {m for r in csv.DictReader(fh, delimiter="\t") if r["decoy"] == "0" and float(r["q_value"]) <= .01 for m in r["group_members"].split(";")}


def best_stage(d):
    best = None
    for f in sorted((d / "diag").glob("*.stage*.tsv")):
        n = int(re.search(r"^#n\t(-?\d+)", f.read_text(), re.M).group(1))
        if best is None or n > best[0]:
            best = n, knots(f)
    return best[1]


def table(u):
    r, rows = rng(u), []
    old = {s: own(X.F / f"harm/search/base.{u}.{s}.tsv") for s in X.SEEDS if (D / f"{u}.{s}/ok").exists()}
    new = {s: own(f"{X.OUT}/search/B/base/seed{s}/{u}.proteins.tsv") for s in X.SEEDS}
    top = max(old, key=lambda s: len(old[s]))
    ref, right = best_stage(D / f"{u}.{top}"), old[top] & max(new.values(), key=len)
    for s in old:
        x, y, prot = anchors(D / f"{u}.{s}")
        good = np.array([bool(p & right) for p in prot])
        fifth = np.searchsorted(np.quantile(x, [.2, .4, .6, .8]), x)
        for name, f in VARIANTS.items():
            cal = f(x, y, s, r)
            off = abs(K.at(cal, x) - K.at(ref, x))
            near = abs(y - K.at(cal, x)) < .3
            rows.append(dict(unit=u, seed=s, variant=name, best_old_seed=top, right=int(good.sum()), median=np.median(off), worst=np.quantile(off, .9), near=near[good].mean() if good.any() else np.nan, near_all=near.mean(),
                             **{f"f{i}": np.median(off[fifth == i]) for i in range(5)}, **{f"n{i}": near[good & (fifth == i)].mean() if (good & (fifth == i)).any() else np.nan for i in range(5)}))
    return rows


def show(t):
    out = pl.read_csv(X.OUT / "look_logs.tsv", separator="\t").filter(pl.col("set") == "B").select(unit="run", seed="seed", group="group", ratio="ratio", outcome="outcome")
    t = t.join(out, on=["unit", "seed"])
    m = lambda c: pl.col(c).drop_nans().median()  # noqa: E731
    for g in ("B Astral", "B HeLa 5 min", "B FAIMS"):
        v = t.filter(pl.col("group") == g)
        print(f"\n{g}, {v.select('unit', 'seed').n_unique()} searches. medians: distance to ref A, worst tenth (min) | ref B: share of likely right anchors within 0.3 min | ref A by fifth of the anchors | ref B by fifth | searches farther from A than today, with a lower B share than today")
        base = v.filter(pl.col("variant") == "today").select("unit", "seed", a0="median", b0="near")
        for name in VARIANTS:
            w = v.filter(pl.col("variant") == name).join(base, on=["unit", "seed"])
            q = w.select(m("median"), m("worst"), m("near"), *[m(f"f{i}") for i in range(5)], *[m(f"n{i}") for i in range(5)]).row(0)
            print(f"  {name:10} {q[0]:.3f} {q[1]:.2f} | {q[2]:.1%} | {' '.join(f'{z:.2f}' for z in q[3:8])} | {' '.join(f'{z:.0%}' for z in q[8:])} | {w.filter(pl.col('median') > pl.col('a0') + 1e-9).height} {w.filter(pl.col('near') < pl.col('b0') - 1e-9).height}")
    print("\nAstral, all against today by outcome of the round: searches; median change of the distance to A; of the B share; Spearman of the change with log(depth new / old)")
    v = t.filter(pl.col("group") == "B Astral")
    w = v.filter(pl.col("variant") == "all").join(v.filter(pl.col("variant") == "today").select("unit", "seed", a0="median", w0="worst", b0="near"), on=["unit", "seed"]).with_columns(da=pl.col("median") - pl.col("a0"), db=pl.col("near") - pl.col("b0"), lr=(pl.col("ratio") + .01).log())
    for o in ("better", "same", "worse"):
        z = w.filter(pl.col("outcome") == o)
        print(f"  {o:6} {z.height:3}  {z['da'].median():+.3f} min  {z['db'].drop_nans().median():+.1%}")
    k = w.filter(pl.col("db").is_not_nan())
    print(f"  Spearman: distance {k.select(pl.corr('da', 'lr', method='spearman')).item():.2f}, B share {k.select(pl.corr('db', 'lr', method='spearman')).item():.2f} (n {k.height})")
    print("without the unit's best old search, which made ref A: today, all: " + ", ".join(f"{v.filter((pl.col('variant') == n) & (pl.col('seed') != pl.col('best_old_seed')))['median'].median():.3f}" for n in ("today", "all")))


if __name__ == "__main__":
    what, units = sys.argv[1], sys.argv[2:] or X.UNITS
    with ProcessPoolExecutor(6) as pool:
        got = [t for v in pool.map({"check": check, "table": table}[what], units) for t in v]
    if what == "check":
        bad = [t for t in got if "DIFFERS" in t or "left out" in t]
        print(f"{len(got) - len(bad)} of {len(got)} searches: old first curve and new first curve reproduced")
        print("\n".join(bad))
    else:
        t = pl.DataFrame(got)
        t.write_csv(X.OUT / "look_curves.tsv", separator="\t")
        show(t)
