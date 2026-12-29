#!/usr/bin/env python3
"""look_follow.py: S1-S4 of look.md"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np
import polars as pl

import curves as K
import look_curves as L
import run as X

SC = X.E / "seed_collapse"


def signed(key):
    u, s, top = key
    x, y, _ = L.anchors(L.D / f"{u}.{s}")
    ref, r = L.best_stage(L.D / f"{u}.{top}"), L.rng(u)
    e = x <= np.quantile(x, .2)
    d = [float(np.median(K.at(c, x[e]) - K.at(ref, x[e]))) for c in (K.today(x, y, s)[0], K.bent(x, y, s, r)[0], K.ransac(x, y, 2.5, s)[0])]
    return dict(unit=u, seed=s, s_today=d[0], s_all=d[1], s_start=d[2])


def long_run(d):
    _, run, seed = d.name.split(".")
    x, y, _ = L.anchors(d)
    ref = L.knots(SC / f"reference/{run}.tsv")
    arm = "t100" if run.startswith("C0") else "base"
    v = pl.read_csv(X.inputs("C", arm, f"TechAE_{run}", 0)[0], separator="\t", columns=["rtApex"])["rtApex"]
    out = {}
    for n in ("today", "all", "start 0.3"):
        out[n] = float(np.quantile(abs(K.at(L.VARIANTS[n](x, y, int(seed), (v.min(), v.max())), x) - K.at(ref, x)), .9))
    return d.name, out


if __name__ == "__main__":
    t = pl.read_csv(X.OUT / "look_curves.tsv", separator="\t")
    o = pl.read_csv(X.OUT / "look_logs.tsv", separator="\t").filter(pl.col("group") == "B Astral").select(unit="run", seed="seed", ratio="ratio", outcome="outcome")
    t = t.join(o, on=["unit", "seed"])
    keys = t.select("unit", "seed", "best_old_seed").unique(maintain_order=True).rows()
    with ProcessPoolExecutor(6, mp_context=get_context("spawn")) as pool:
        sg = pl.DataFrame(list(pool.map(signed, keys))).join(o, on=["unit", "seed"])
        lr = list(pool.map(long_run, sorted(d for d in SC.glob("q1.*") if "200pg" not in d.name)))
    print("S1, first fifth, curve minus ref A (min): median; searches above +0.3, below -0.3, of", sg.height)
    for c in ("s_today", "s_all", "s_start"):
        print(f"  {c[2:]:6} {sg[c].median():+.2f}  {(sg[c] > .3).sum()} {(sg[c] < -.3).sum()}")
    get = lambda n: t.filter(pl.col("variant") == n).select("unit", "seed", "outcome", "ratio", "f0", "n0")  # noqa: E731
    w = get("all").join(get("today").select("unit", "seed", tf="f0", tn="n0"), on=["unit", "seed"]).join(get("start 0.3").select("unit", "seed", nf="f0", nn="n0"), on=["unit", "seed"])
    w = w.with_columns(dn=pl.col("n0") - pl.col("tn"), df=pl.col("f0") - pl.col("tf"), lr=(pl.col("ratio") + .01).log())
    k = w.filter(pl.col("dn").is_not_nan())
    print(f"S2, first fifth, all against today: Spearman with log(depth new / old): B share {k.select(pl.corr('dn', 'lr', method='spearman')).item():.2f} (n {k.height}), distance {w.select(pl.corr('df', 'lr', method='spearman')).item():.2f}")
    for g in ("better", "same", "worse"):
        z = w.filter(pl.col("outcome") == g)
        print(f"  {g:6} {z.height:2}: distance {z['tf'].median():.2f} > {z['f0'].median():.2f} min, B share {z['tn'].drop_nans().median():.0%} > {z['n0'].drop_nans().median():.0%}; over 0.3 min farther than today {(z['df'] > .3).sum()}")
    z = w.filter(pl.col("outcome") == "worse")
    print(f"S3, start 0.3 within 0.1 min of today in the first fifth: {(z['nf'] <= z['tf'] + .1).sum()} of {z.height} worse searches; all {(z['f0'] <= z['tf'] + .1).sum()}")
    print("S4, long runs, worst tenth to the reference (min), rt seed of the search")
    for n, v in lr:
        print(f"  {n:9} " + "  ".join(f"{a} {b:5.1f}" for a, b in v.items()))
    print("  median    " + "  ".join(f"{a} {np.median([v[a] for _, v in lr]):5.1f}" for a in lr[0][1]))
    print("  lowest worst tenth:", dict(Counter(min(v, key=v.get) for _, v in lr)))
