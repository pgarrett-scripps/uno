#!/usr/bin/env python3
"""Judge the frozen seed consensus (mean score, fixed decoys, k = 3) on one arm.

  consensus_check.py ARM

Pass marks, fixed 2026-12-22 before any raw-arm search. Ratios are to the single search:
  a  own-1% human list: median over files, 95% file-bootstrap lower end above 1
  b  ranking depth at 5%: same
  c  pooled own-1% yeast/human at most 1.10 times the single search
  d  1 ng and 200 pg files pooled: own-1% entrapment estimate at or below 1.0%
Both decoy seeds and all ten triples of the five searches are used. k = 5 is reported,
not judged."""
import random
import statistics as st
import sys
from concurrent.futures import ProcessPoolExecutor

import consensus as C
import scoreboard as S


def main(arm):
    inp = S.inputs()
    scale, load = inp["n_human"] / inp["n_yeast"], {f["dataset"]: f["load"] for f in inp["files"]}
    names = ("base", "consB_r1", "consB_r2", "consB_r3", "consB_r4")
    jobs = [((arm, d), [("B", ("mean",), [[S.RUNS / n / f"{arm}.{d}.{s}.tsv" for n in names] for s in (0, 1)])],
             scale, 10) for d in load]
    with ProcessPoolExecutor(6) as ex:
        res = {u[1]: r for u, r in ex.map(C.score_unit, jobs)}

    def row(d, key):
        v = res[d][key]
        return dict(d1=st.median(x["d1"] for x in v), d5=st.median(x["d5"] for x in v),
                    h=st.mean(x["own1"][0] for x in v), y=st.mean(x["own1"][1] for x in v),
                    h5=st.mean(x["own5"][0] for x in v), y5=st.mean(x["own5"][1] for x in v))
    one = {d: row(d, ("B", "single", 1)) for d in load}
    for k in (3, 5):
        new = {d: row(d, ("B", "mean", k)) for d in load}

        def stats(ds):
            tot = lambda t, key: sum(t[d][key] for d in ds)  # noqa: E731
            med = lambda key: st.median(new[d][key] / max(1, one[d][key]) for d in ds)  # noqa: E731
            est = lambda t, a, b: C.estimate(tot(t, a), tot(t, b), scale)  # noqa: E731
            fold = (tot(new, "y") / tot(new, "h")) / (tot(one, "y") / tot(one, "h")) if tot(one, "y") else float("nan")
            return dict(list1=med("h"), depth5=med("d5"), depth1=med("d1"), list5=med("h5"), fold=fold,
                        est1=est(new, "h", "y"), single1=est(one, "h", "y"),
                        est5=est(new, "h5", "y5"), single5=est(one, "h5", "y5"),
                        pooled_list1=tot(new, "h") / tot(one, "h"), yeast=(tot(one, "y"), tot(new, "y")))

        def interval(ds, key):
            rng = random.Random(0)
            v = sorted(stats(rng.choices(ds, k=len(ds)))[key] for _ in range(4000))
            return v[100], v[3899]
        ds = list(load)
        s, low = stats(ds), [d for d in ds if load[d] in ("1ng", "200pg")]
        print(f"\n{arm}, k = {k}, {len(ds)} files")
        for key in ("list1", "depth5", "depth1", "list5", "fold", "est1", "est5"):
            print(f"  {key:7s} {s[key]:.4f} ({interval(ds, key)[0]:.4f}-{interval(ds, key)[1]:.4f})")
        print(f"  single est1 {s['single1']:.4f} est5 {s['single5']:.4f}; pooled own-1% list x{s['pooled_list1']:.3f}; "
              f"yeast per search {s['yeast'][0]:.1f} > {s['yeast'][1]:.1f}; "
              f"longer own-1% list on {sum(new[d]['h'] > one[d]['h'] for d in ds)}/{len(ds)} files")
        for g in dict.fromkeys(load.values()):
            q = stats([d for d in ds if load[d] == g])
            print(f"  {g:9s} own-1% x{q['list1']:.3f}, 5% depth x{q['depth5']:.3f}, est1 {q['single1']:.4f} > {q['est1']:.4f}, "
                  f"yeast {q['yeast'][0]:.1f} > {q['yeast'][1]:.1f}")
        lo = stats(low)
        print(f"  1 ng + 200 pg pooled: est1 {lo['single1']:.4f} > {lo['est1']:.4f} "
              f"({interval(low, 'est1')[0]:.4f}-{interval(low, 'est1')[1]:.4f})")
        if k == 3:
            marks = {"a": interval(ds, "list1")[0] > 1, "b": interval(ds, "depth5")[0] > 1,
                     "c": s["fold"] <= 1.10, "d": lo["est1"] <= 0.01}
            print("  ", *(f"{m} {'pass' if ok else 'FAIL'}" for m, ok in marks.items()),
                  "=>", "PASS" if all(marks.values()) else "FAIL")


if __name__ == "__main__":
    main(sys.argv[1])
