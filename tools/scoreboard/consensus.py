#!/usr/bin/env python3
"""Offline prototype: combine k searches of one file into one protein list, then
judge depth and calibration against the single searches. No engine code.

  mean    mean binomial score over searches (a protein missing from one scores 0),
          target/decoy pair competition on the mean, then uno's (decoys+1)/targets walk.
          Used for design A (every seed varies) and B (one decoy set, other seeds vary).
  medianq median over searches of uno's own q-value (missing = 1). Design C.
  error   per search, the decoy rate d along the ranking (isotonic, score ties pooled)
          gives each target an error probability d / (1 - d); average it over searches
          (missing = 1); q is the running mean of that average. Design D.

  consensus.py [ARM ..]   compare the designs on the scoreboard's archived searches

Calibration is the combined entrapment estimate on the design's own q list:
yeast * (1 + n_human / n_yeast) / (human + yeast).
"""
import csv
import json
import random
import statistics as st
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, groupby


def load(path):
    """[(accession, is_decoy, score, q)] in file order."""
    with open(path) as fh:
        return [(r["accession"], r["decoy"] not in ("0", "False", "false"),
                 float(r["binomial_score"]), float(r["q_value"]))
                for r in csv.DictReader(fh, delimiter="\t")]


def walk(rows):
    """uno's q: (decoys + 1) / targets down the list, then a running minimum from the
    bottom. `rows` are (accession, is_decoy, score), best first."""
    t = d = 0
    q = []
    for _, decoy, _ in rows:
        d += decoy
        t += not decoy
        q.append((d + 1) / t if t else 1.0)
    low = float("inf")
    for i in range(len(q) - 1, -1, -1):
        low = min(low, q[i])
        q[i] = min(low, 1.0)
    return q


def require_passes(run, k, expected=None):
    """Exit unless every search in `run` says in its manifest that it averaged k passes."""
    seen = {}
    for p in sorted(run.glob("*.tsv")):
        m = json.loads(p.with_name(p.stem + ".part.manifest.json").read_text())
        seen[p.name] = len(m["consensus_passes"]) or 1
    wrong = [n for n, x in seen.items() if x != k]
    if wrong or not seen or (expected and len(seen) != expected):
        sys.exit(f"{run.name}: {len(seen)} searches, {len(wrong)} not run with {k} passes")


def mean_design(searches):
    k, total = len(searches), defaultdict(float)
    for rows in searches:
        for acc, decoy, score, _ in rows:
            total[acc, decoy] += score / k
    kept = [(a, d, s) for (a, d), s in total.items() if s > total.get((a, not d), 0) or
            (s == total.get((a, not d), 0) and d)]
    kept.sort(key=lambda r: (-r[2], not r[1], r[0]))  # decoys first within a tie
    return [(a, s, q) for (a, d, s), q in zip(kept, walk(kept)) if not d]


def medianq_design(searches):
    qs, score = defaultdict(list), defaultdict(float)
    for rows in searches:
        for acc, decoy, s, q in rows:
            if not decoy:
                qs[acc].append(q)
                score[acc] += s / len(searches)
    out = []
    for acc, v in qs.items():
        q = st.median(v + [1.0] * (len(searches) - len(v)))
        out.append((acc, (-q, score[acc]), q))  # rank by q, mean score within ties
    return out


def error_probability(rows):
    """{target accession: error probability} for one search."""
    blocks = []  # [decoys, proteins, target accessions], decoy rate rising down the list
    for _, tied in groupby(sorted(rows, key=lambda r: -r[2]), key=lambda r: r[2]):
        tied = list(tied)
        blocks.append([sum(r[1] for r in tied), len(tied), [r[0] for r in tied if not r[1]]])
        while len(blocks) > 1 and blocks[-2][0] * blocks[-1][1] >= blocks[-1][0] * blocks[-2][1]:
            d, n, accs = blocks.pop()
            blocks[-1][0] += d
            blocks[-1][1] += n
            blocks[-1][2] += accs
    return {a: min(1.0, d / (n - d)) if n > d else 1.0 for d, n, accs in blocks for a in accs}


def error_design(searches):
    k, score, err = len(searches), defaultdict(float), defaultdict(lambda: 1.0)
    for rows in searches:
        for acc, decoy, s, _ in rows:
            if not decoy:
                score[acc] += s / k
        for acc, e in error_probability(rows).items():
            err[acc] -= (1.0 - e) / k
    out, total = [], 0.0
    for i, acc in enumerate(sorted(score, key=lambda a: (err[a], -score[a], a)), 1):
        total += max(0.0, err[acc])
        out.append((acc, (-err[acc], score[acc]), total / i))
    return out


def judge(targets, scale):
    """Depth at 1% and 5% entrapment ratio, and (human, yeast) on the own 1% and 5% lists."""
    rows, own = [], {0.01: [0, 0], 0.05: [0, 0]}
    for acc, key, q in targets:
        h, y = "_HUMAN" in acc, "_YEAST" in acc
        if h == y:
            continue
        rows.append((key, h))
        for cut, c in own.items():
            if q <= cut:
                c[y] += 1
    rows.sort(key=lambda r: (r[0], not r[1]), reverse=True)  # yeast first within a tie
    human = yeast = d1 = d5 = 0
    for _, h in rows:
        human += h
        yeast += not h
        if human:
            r = yeast * scale / human
            d1, d5 = (human if r <= 0.01 else d1), (human if r <= 0.05 else d5)
    return dict(d1=d1, d5=d5, own1=own[0.01], own5=own[0.05])


def estimate(h, y, scale):
    return y * (1 + scale) / (h + y) if h + y else float("nan")


DESIGNS = {"mean": mean_design, "medianq": medianq_design, "error": error_design}


def score_unit(job):
    """{design: [judge(..) per draw]} for one file and arm. `pools` maps a label to groups
    of searches that may be combined with each other."""
    unit, pools, scale, max_draws = job
    out = {}
    for label, wanted, groups in pools:
        for g, paths in enumerate(groups):
            runs = [load(p) for p in paths]
            for rows in runs:
                out.setdefault((label, "single", 1), []).append(
                    judge([(a, s, q) for a, d, s, q in rows if not d], scale))
                out.setdefault((label, "error", 1), []).append(judge(error_design([rows]), scale))
            for k in (3, 5):
                draws = list(combinations(range(len(runs)), k))
                if len(draws) > max_draws:
                    draws = random.Random(g).sample(draws, max_draws)
                for draw in draws:
                    for name in wanted:
                        out.setdefault((label, name, k), []).append(
                            judge(DESIGNS[name]([runs[i] for i in draw]), scale))
    return unit, out


def summarise(results, load_of, scale, boots=4000):
    """One row per design; intervals resample files, keeping both arms of a file together."""
    keys = sorted({k for _, r in results for k in r}, key=lambda k: (k[0], k[2], k[1]))
    print("pool design k | units | 1% depth x | 5% depth x | own-1% human x | own-1% estimate | own-5% human x | own-5% estimate")
    for key in keys:
        files = defaultdict(list)
        for (_, d), r in results:
            if key not in r:
                continue
            ref, new = r[key[0], "single", 1], r[key]
            row = [st.median(x[c] for x in new) / max(1, st.median(x[c] for x in ref)) for c in ("d1", "d5")]
            row += [st.mean(x[o][i] for x in v) for v in (ref, new) for o in ("own1", "own5") for i in (0, 1)]
            files[d].append(row)

        def stats(ds):
            rows = [r for d in ds for r in files[d]]
            t = [sum(r[i] for r in rows) for i in range(2, 10)]
            return [st.median(r[0] for r in rows), st.median(r[1] for r in rows),
                    t[4] / max(t[0], 1), estimate(t[4], t[5], scale),
                    t[6] / max(t[2], 1), estimate(t[6], t[7], scale)]
        names, rng = sorted(files), random.Random(0)
        point = stats(names)
        sims = [stats(rng.choices(names, k=len(names))) for _ in range(boots)] if len(names) > 1 else [point]
        cells = []
        for i, p in enumerate(point):
            v = sorted(x[i] for x in sims)
            lo, hi = v[int(0.025 * len(v))], v[int(0.975 * len(v))]
            cells.append(f"{p:.2%} ({lo:.2%}-{hi:.2%})" if i in (3, 5) else f"{p:.3f} ({lo:.3f}-{hi:.3f})")
        print(*key, sep=" ", end=" | ")
        print(sum(map(len, files.values())), *cells, sep=" | ")


def main(arms):
    import scoreboard as S
    arms = arms or S.ARMS
    inp = S.inputs()
    scale, load_of = inp["n_human"] / inp["n_yeast"], {f["dataset"]: f["load"] for f in inp["files"]}
    jobs = []
    for arm in arms:
        for d in load_of:
            vary = sorted((S.RUNS / "base").glob(f"{arm}.{d}.*.tsv")) + sorted((S.RUNS / "base_s34").glob(f"{arm}.{d}.*.tsv"))
            fixed = []
            for s in (0, 1):  # one decoy set per group; only the other seeds differ
                g = [S.RUNS / n / f"{arm}.{d}.{s}.tsv" for n in ("base", *(f"consB_r{r}" for r in range(1, 5)))]
                if all(p.exists() for p in g):
                    fixed.append(g)
            pools = [("vary-all", ("mean", "medianq", "error"), [vary])]
            if len(fixed) == 2:
                pools.append(("fixed-decoys", ("mean", "medianq", "error"), fixed))
            jobs.append(((arm, d), pools, scale, 6))
    with ProcessPoolExecutor(6) as ex:
        results = list(ex.map(score_unit, jobs))
    groups = {"ALL": set(load_of.values()), "DirectMS1": {"DirectMS1"}, "Astral 10-100 ng": {"10ng", "100ng"},
              "Astral 1 ng": {"1ng"}, "Astral 200 pg": {"200pg"}}
    for name, loads in groups.items():
        print(f"\n## {name}")
        summarise([r for r in results if load_of[r[0][1]] in loads], load_of, scale)


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
