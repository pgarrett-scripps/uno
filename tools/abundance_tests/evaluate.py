"""Report B: do better tests on unchanged ratio abundances give fewer false calls?

  evaluate.py [--shuffle]      --shuffle permutes species labels (code check, no real result)

Fixed before any species result was seen (2026-12-23):
- values: ratio abundance as on next; groups tested as in the baseline (2+ peptides, values in
  two thirds of the runs of each side); BH at 5% within each contrast
- (i) human share of the calls and true calls (changing species, right direction) at 5%
- (ii) human share at the SAME number of true calls: in each contrast rows are taken in order of
  p until the baseline's number of true calls is reached (human rows first within a tie), then
  human rows and rows taken are summed over contrasts. A contrast that never reaches it makes
  the file count as not improved.
- arm 5 is limma's treat with its default bound, a 1.2-fold change, on the arm of 2-4 that
  improves (ii) in most files (tie: lower human share over all six files)
- an arm is useful if (ii) is lower than the baseline's in at least 5 of the 6 files
- same-condition 2 v 2 splits: every call is false. Reported, not judged
- PXD028735 12 v 12 is development data here. It is 3 preparations x 4 injections, so three arms
  average the injections first; they are compared with the baseline on 12 v 12"""
import argparse
import contextlib
import csv
import io
import itertools
import pickle
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "matrix_diagnosis"), str(HERE)]
import rollup_check as K  # noqa: E402
import moderated_tests as T  # noqa: E402

np.seterr(all="ignore")
EXP = HERE.parents[1] / "experiments"
LFC = np.log2(1.2)
BINS = ((2, 2), (3, 4), (5, 7), (8, 10**9))
RNG = np.random.default_rng(0)


def finish(d, shuffle):
    if shuffle:
        d["species"] = RNG.permutation(d["species"])
    return d


def development(key):
    d = pickle.load(open(EXP / f"matrix_diag/{key}.pkl", "rb"))
    V = d["cell"]["lfq_intensity"]
    rows = defaultdict(list)
    for o in d["rows"]:
        if o["group"]:
            rows[o["group"]].append((o["pep"], np.log2(np.where(V[o["c"]] > 0, V[o["c"]], np.nan))))
    names = sorted(rows)
    cache = EXP / f"abundance_tests/{key}.npy"
    if not cache.exists():
        Y = np.array([K.rollup(np.array([x for _, x in rows[n]]))[0] for n in names])
        Y -= np.nanmean(Y, 1, keepdims=True)
        cache.parent.mkdir(exist_ok=True)
        np.save(cache, Y - np.array([K.mode(Y[:, j]) for j in range(Y.shape[1])]))
    Y = np.load(cache)
    amount = dict(A=1, B=1.5, C=2, D=2.5, E=3) if "ionstar" in key else dict(yeast3p3=1, yeast5=1.5, yeast10=3)
    cond = {c: [i for i, r in enumerate(d["runs"]) if d["design"][r] == c] for c in amount}
    return dict(Y=Y, peptides=[rows[n] for n in names], species=np.array([K.sp([n]) for n in names]), cond=cond,
                contrasts=list(itertools.combinations(amount, 2)), sign=defaultdict(lambda: 1),
                counts=np.array([len({p for p, x in rows[n] if np.isfinite(x).any()}) for n in names]))


def pxd028735(seed):
    sys.path.insert(0, str(Path.home() / "Repos/uno-lfq-paper/benchmark"))
    from quantitative_mapping import admitted, native_group_assignments, table
    folder = EXP / f"confirm/seed{seed}/ratio"
    with open(folder / "abundance.tsv") as fh:
        groups = list(csv.DictReader(fh, delimiter="\t"))
    runs = list(groups[0])[4:]
    log = lambda r: np.log2([float(r[c]) or np.nan for c in runs])  # noqa: E731
    lfq = list(table(folder / "lfq.tsv"))
    _, assign = native_group_assignments(lfq, admitted(folder / "proteins.tsv"))
    rows = defaultdict(list)
    for r in lfq:
        g = assign.get((r["decoy"], r["peptide"]))
        if g and g[0] == "0":
            rows[g[1]].append((r["peptide"], log(r)))
    names = [g["accession"] for g in groups]
    # columns in the order condition, preparation, injection
    at = [next(i for i, r in enumerate(runs) if f"Condition_{c}_Sample_{p}_0{k}" in r)
          for c in "BA" for p in ("Alpha", "Beta", "Gamma") for k in (1, 2, 3, 4)]
    return dict(Y=np.array([log(g) for g in groups])[:, at], peptides=[[(p, x[at]) for p, x in rows[n]] for n in names],
                species=np.array([K.sp(g["group_members"].split(";")) for g in groups]), cond={"B": list(range(12)), "A": list(range(12, 24))},
                contrasts=[("B", "A")], sign={"YEAST": 1, "ECOLI": -1},
                counts=np.array([len({p for p, x in rows[n] if np.isfinite(x).any()}) for n in names]))


def eligible(d, lo, hi):
    Y, need = d["Y"], lambda c: max(2, int(np.ceil(2 * len(c) / 3)))
    return np.flatnonzero((np.isfinite(Y[:, lo]).sum(1) >= need(lo)) & (np.isfinite(Y[:, hi]).sum(1) >= need(hi)) & (d["counts"] >= 2))


def run_arm(name, d, cond, lo, hi, lfc=0.0):
    memo, at = d.setdefault("memo", {}), (name, tuple(lo), tuple(hi))
    i = eligible(d, lo, hi)
    f = T.ARMS[name][0]
    out = memo[at] = memo.get(at) or f(d["Y"][i], cond, lo, hi, counts=d["counts"][i], peptides=[d["peptides"][g] for g in i])
    return i, out[0], T.pvalue(*out, lfc=lfc)


def averaged(name, d, paired=False):
    """12 v 12 with the four injections of each preparation averaged: 3 v 3."""
    mean = lambda x: np.array([np.nanmean(x[..., 4 * k:4 * k + 4], -1) for k in range(6)]).T  # noqa: E731
    i = eligible(d, d["cond"]["B"], d["cond"]["A"])
    Y = mean(d["Y"][i])
    keep = np.isfinite(Y).all(1)
    i, Y = i[keep], Y[keep]
    if paired:  # preparation as a block: the three A - B differences, moderated
        diff = Y[:, 3:] - Y[:, :3]
        post, d0 = T.squeeze(np.var(diff, 1, ddof=1), np.full(len(Y), 2.0))
        return i, diff.mean(1), T.pvalue(diff.mean(1), np.sqrt(post / 3), np.minimum(2 + d0, 2 * len(Y)))
    cond = {"B": [0, 1, 2], "A": [3, 4, 5]}
    out = T.ARMS[name][0](Y, cond, [0, 1, 2], [3, 4, 5], counts=d["counts"][i],
                          peptides=[[(p, mean(x)) for p, x in d["peptides"][g]] for g in i])
    return i, out[0], T.pvalue(*out)


def judge(d, results, target=None):
    """results: per contrast (groups, effect, p). Returns the numbers of (i) and (ii)."""
    r = dict(human=0, calls=0, true=[], bins=np.zeros((len(BINS), 3), int), h2=0, n2=0, reached=True)
    for k, (i, d_, p) in enumerate(results):
        s = d["species"][i]
        human = s == "HUMAN"
        true = np.array([x in ("YEAST", "ECOLI") and e * d["sign"][x] > 0 for x, e in zip(s, d_)])
        call = K.Q.bh(p) <= 0.05
        r["human"] += (call & human).sum()
        r["calls"] += call.sum()
        r["true"].append((call & true).sum())
        for b, (lo, hi) in enumerate(BINS):
            m = call & (d["counts"][i] >= lo) & (d["counts"][i] <= hi)
            r["bins"][b] += (m & human).sum(), m.sum(), (m & true).sum()
        want = r["true"][-1] if target is None else target[k]
        if want:
            o = np.lexsort((~human, p))
            hit = np.flatnonzero(np.cumsum(true[o]) >= want)
            if len(hit):
                r["h2"] += human[o][:hit[0] + 1].sum()
                r["n2"] += hit[0] + 1
            else:
                r["reached"] = False
    r["share2"] = r["h2"] / max(r["n2"], 1) if r["reached"] else np.inf
    return r


def line(name, r, base):
    t = sum(r["true"])
    ii = f"{r['h2']}/{r['n2']} = {r['share2']:.1%}" if r["reached"] else "never reaches the baseline's true calls"
    bins = " ".join(f"{h}/{n}({t_})" for h, n, t_ in r["bins"])
    print(f"  {name:28s} (i) {r['human']}/{r['calls']} = {r['human'] / max(r['calls'], 1):.1%}, true {t} | (ii) {ii}"
          f"{' better' if r['share2'] < base['share2'] else ''} | by peptides 2, 3-4, 5-7, 8+: {bins}")


def splits(d, name, lfc=0.0):
    calls = tests = 0
    for c, i in d["cond"].items():
        if len(i) == 4:
            for j in i[1:]:
                a = [i[0], j]
                b = [x for x in i if x not in a]
                cond = {**{k: v for k, v in d["cond"].items() if k != c}, "s1": a, "s2": b}
                p = run_arm(name, d, cond, a, b, lfc)[2]
                calls, tests = calls + (K.Q.bh(p) <= 0.05).sum(), tests + len(p)
    return calls, tests


def one_file(key, shuffle):
    """All arms on one development file: (results by arm, printed lines)."""
    d, res, text = finish(development(key), shuffle), {}, io.StringIO()
    with contextlib.redirect_stdout(text):
        print(f"\n== {key}: {len(d['Y'])} groups, {len(d['contrasts'])} contrasts")
        for name in list(T.ARMS) + [f"5 treat on {n}" for n in list(T.ARMS)[1:]]:
            lfc = LFC if name[0] == "5" else 0.0
            f = name.removeprefix("5 treat on ")
            out = [run_arm(f, d, d["cond"], d["cond"][lo], d["cond"][hi], lfc) for lo, hi in d["contrasts"]]
            base = res.get("1 welch")
            r = res[name] = judge(d, out, base["true"] if base else None)
            line(name, r, base or r)
            c, n = splits(d, f, lfc)
            print(f"  {'':28s} same-condition splits: {c} false calls in {n} tests")
    return res, text.getvalue()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shuffle", action="store_true")
    a = ap.parse_args()
    files = ["ionstar", "ionstar1", "ionstar2", "validation", "validation1", "validation2"]
    res = {}
    with ProcessPoolExecutor(3) as pool:
        for key, (r, text) in zip(files, pool.map(one_file, files, [a.shuffle] * 6)):
            res.update({(n, key): v for n, v in r.items()})
            print(text, end="", flush=True)
    base = {k: res["1 welch", k] for k in files}

    def summary(name):
        better = sum(res[name, k]["share2"] < base[k]["share2"] for k in files)
        ok = all(res[name, k]["reached"] for k in files)
        share = sum(res[name, k]["h2"] for k in files) / sum(res[name, k]["n2"] for k in files) if ok else np.inf
        return better, share
    print("\nVERDICT on (ii), six files")
    b0 = sum(base[k]["h2"] for k in files) / sum(base[k]["n2"] for k in files)
    best = max(list(T.ARMS)[1:], key=lambda n: (summary(n)[0], -summary(n)[1]))
    for name in [*list(T.ARMS)[1:], f"5 treat on {best}"]:
        n, share = summary(name)
        print(f"  {name:28s} better in {n} of 6, pooled {share:.1%} against {b0:.1%}: {'USEFUL' if n >= 5 else 'not useful'}")
    print("\n== PXD028735 12 v 12 (development data for this question)")
    for seed in (0, 1, 2):
        d = finish(pxd028735(seed), a.shuffle)
        first = None
        print(f" seed {seed}: {len(d['Y'])} groups")
        arms = [(n, lambda n=n: run_arm(n, d, d["cond"], d["cond"]["B"], d["cond"]["A"])) for n in T.ARMS]
        arms.append((f"5 treat on {best}", lambda: run_arm(best, d, d["cond"], d["cond"]["B"], d["cond"]["A"], LFC)))
        arms += [("averaged, welch 3 v 3", lambda: averaged("1 welch", d)), ("averaged, moderated 3 v 3", lambda: averaged("2 moderated", d)),
                 ("averaged, moderated, blocked", lambda: averaged("2 moderated", d, True))]
        for name, f in arms:
            r = judge(d, [f()], first["true"] if first else None)
            first = first or r
            line(name, r, first)


if __name__ == "__main__":
    main()
