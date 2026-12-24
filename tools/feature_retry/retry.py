"""Second-hit retry (report A): drop features that disagree with their protein, try the next peptide.

  retry.py --selftest            checks on simulated data
  retry.py --label-free          how many second candidates there are; reads no species
  retry.py --shuffle             whole evaluation with species labels permuted (code check)
  retry.py                       the evaluation

Input: experiments/retry/KEY.{lfq,proteins}.tsv, KEY.candidates.tsv.gz (UNO_MATCH_CANDIDATES on
branch feat/candidate-export) and KEY.reassign.* (--profile-reassign). Baseline abundance is
uno's ratio method. Fixed before any species result was seen (2026-12-23):

- groups and identifications stay as they are; target and decoy groups take the same steps
- a feature is judged in groups of 4+ features, against the group's profile fitted WITHOUT it:
  root mean square of its log2 residuals (centred by their median) over the 4+ runs they share
- dropped if that exceeds the group's median + 2.5 x 1.4826 x max(MAD, 0.03), as in the lead's
  rollup_alt.py. If fewer than 3 features would stay, the group drops none
- one retry per dropped feature: among uno's matches of that feature with a deviation of at most
  9, other than its own peptide and group, whose peptide belongs to exactly one group with 3+
  kept features, the one with the lowest deviation. It is accepted if the feature meets that
  group's own limit; the profile there never contains the feature. Otherwise it stays dropped
- uno's table holds one feature per peptide, and the retry keeps that: a candidate peptide that a
  kept feature already quantifies is skipped and the next one is looked at; if two dropped
  features want the same peptide, the lower deviation gets it and the other stays dropped. A
  peptide whose own feature was dropped is free. So a retry can add a peptide to a protein but
  never a second feature of one, and another charge state of a known peptide is not recovered
- control: the same next-best candidates, permuted among the dropped features within fifths of
  deviation, so the peptides, groups and errors are alike but the pairing is random. Mean of 5 draws
- one pass; species, conditions and ratios are not read before the evaluation

USEFUL only if in 5 of 6 files the retry beats the baseline AND the control: human share of the
Welch calls lower, true calls at least equal, median error of changing groups not higher (3
decimals). The moderated t with treat at 1.2-fold is a reported column, not judged."""
import argparse
import csv
import gzip
import io
import contextlib
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "matrix_diagnosis"), str(HERE.parent / "abundance_tests"), str(Path.home() / "Repos/uno-lfq-paper/benchmark")]
import evaluate as E  # noqa: E402
import rollup_check as K  # noqa: E402

np.seterr(all="ignore")
DIR = HERE.parents[1] / "experiments/retry"
FILES = ["ionstar0", "ionstar1", "ionstar2", "validation0", "validation1", "validation2"]
JUDGED, KEEP, SHARED, MADS, FLOOR, DEVIATION, DRAWS = 4, 3, 4, 2.5, 0.03, 9.0, 5
AMOUNT = {"ionstar": dict(A=1, B=1.5, C=2, D=2.5, E=3), "validation": dict(yeast3p3=1, yeast5=1.5, yeast10=3)}


def rms(x, y):
    r = x - y
    ok = np.isfinite(r)
    if ok.sum() < SHARED:
        return np.nan
    r = r[ok] - np.median(r[ok])
    return np.sqrt(np.mean(r**2))


def leave_one_out(L):
    """rollup(L without row i) for every i. Medians without one value come from the sorted values."""
    n, m = L.shape
    D = L[:, :, None] - L[:, None, :]
    fin = np.isfinite(D)
    count = fin.sum(0)
    order = np.argsort(np.where(fin, D, np.inf), axis=0, kind="stable")
    S = np.take_along_axis(np.where(fin, D, np.inf), order, 0)
    rank = np.argsort(order, axis=0, kind="stable")
    left = count - fin  # values left in each cell when row i is out
    def kth(k):  # k-th smallest of the rest
        return np.take_along_axis(S, np.clip(k + (fin & (rank <= k)), 0, n - 1), 0)
    med = (kth((left - 1) // 2) + kth(left // 2)) / 2
    ok = (left >= min(2, n - 1)) & ~np.eye(m, dtype=bool)
    full = ok.sum((1, 2)) == m * (m - 1)
    out = np.where(ok, med, 0).sum(2) / m
    for i in np.flatnonzero(~full):
        out[i] = K.rollup(np.delete(L, i, 0))[0]
    return out


def judge_group(L):
    """(kept mask, limit) of one group. limit is NaN where features are not judged."""
    keep = np.ones(len(L), bool)
    if len(L) < JUDGED:
        return keep, np.nan
    y = leave_one_out(L)
    r = np.array([rms(a, b) for a, b in zip(L, y)])
    ok = np.isfinite(r)
    if ok.sum() < JUDGED:
        return keep, np.nan
    mid = np.median(r[ok])
    limit = mid + MADS * 1.4826 * max(np.median(np.abs(r[ok] - mid)), FLOOR)
    new = ~(r > limit)
    return (new, limit) if new.sum() >= KEEP else (keep, limit)


def refit(rows, next_best, rng=None):
    """rows: group -> list of (feature, peptide, log2 values). Returns the arms' rows and counts."""
    kept, dropped, limit = {}, [], {}
    for g in sorted(rows):
        mask, limit[g] = judge_group(np.array([x for _, _, x in rows[g]]))
        kept[g] = [r for r, k in zip(rows[g], mask) if k]
        dropped += [(g, r) for r, k in zip(rows[g], mask) if not k]
    profile = {g: K.rollup(np.array([x for _, _, x in r]))[0] for g, r in kept.items() if len(r) >= KEEP}
    taken = {(g[0], p) for g, r in kept.items() for _, p, _ in r}
    tries, blocked = [], 0  # (dropped index, deviation, group, peptide)
    for i, (g, (f, pep, _)) in enumerate(dropped):
        for dev, peptide, target in next_best(f):
            if dev <= DEVIATION and peptide != pep and target != g and target in profile and np.isfinite(limit[target]):
                if (target[0], peptide) in taken:
                    blocked += 1
                    continue
                tries.append((i, dev, target, peptide))
                break

    best = {}
    for t in sorted(tries, key=lambda t: (t[1], t[0])):
        best.setdefault((t[2][0], t[3]), t)
    collisions, tries = len(tries) - len(best), sorted(best.values())

    def attempt(pairs):
        out, landed = {g: list(r) for g, r in kept.items()}, defaultdict(int)
        for i, _, g, pep in pairs:
            f, _, x = dropped[i][1]
            r = rms(x, profile[g])
            landed["tried", g[0]] += 1
            if r <= limit[g]:
                out[g].append((f, pep, x))
                landed["accepted", g[0]] += 1
        return out, dict(landed)

    control = []
    rng = rng or np.random.default_rng(0)
    for _ in range(DRAWS):
        order = np.argsort([t[1] for t in tries], kind="stable")
        pairs = []
        for part in np.array_split(order, 5):
            pick = rng.permutation(part)
            pairs += [(tries[a][0], *tries[b][1:]) for a, b in zip(part, pick)
                      if a != b and tries[b][2] != dropped[tries[a][0]][0]]
        control.append(attempt(pairs))
    n = sum(map(len, rows.values()))
    return kept, attempt(tries), control, dict(features=n, dropped=len(dropped), retried=len(tries), blocked=blocked, collisions=collisions, dropped_features={r[0] for _, r in dropped})


def read_rows(key):
    from quantitative_mapping import admitted, native_group_assignments, table
    lfq = list(table(DIR / f"{key}.lfq.tsv"))
    base = key.split(".")[0]
    groups, assign = native_group_assignments(lfq, admitted(DIR / f"{key}.proteins.tsv"))
    runs = list(lfq[0])[6:]
    rows = defaultdict(list)
    for r in lfq:
        g = assign.get((r["decoy"], r["peptide"]))
        if g:
            v = np.array([float(r[c]) for c in runs])
            rows[g].append(((r["charge"], r["mass"], r["rt"]), r["peptide"], np.log2(np.where(v > 0, v, np.nan))))
    return runs, dict(rows), groups, assign, base


def candidates(key, wanted, groups, assign):
    """Matches of the wanted features: feature key -> sorted (deviation, peptide, group)."""
    member = {(k[0], p): k for k, ps in groups.items() for p in ps}
    out, ids, seen = defaultdict(list), defaultdict(set), defaultdict(list)
    with gzip.open(DIR / f"{key}.candidates.tsv.gz", "rt") as fh:
        next(fh)
        for r in csv.reader(fh, delimiter="\t"):
            if r[0] == "feature" or (at := (r[1], r[2], r[3])) not in wanted:
                continue
            ids[at].add(r[0])
            seen[at].append((float(r[9]), r[4], r[5]))
            g = assign.get((r[5], r[4]))
            touch = {g} if g else {member[r[5], p] for p in r[6].split(";") if (r[5], p) in member}
            if len(touch) == 1:
                out[at].append((float(r[9]), r[4], next(iter(touch))))
    twins = {k for k, v in ids.items() if len(v) > 1}  # two features printed alike: no retry
    return {k: sorted(v) for k, v in out.items() if k not in twins}, len(twins), len(wanted - set(ids)), seen


def dataset(rows, runs, design, amount, species):
    """The dictionary evaluate.py works on, from target groups."""
    names = sorted(g for g in rows if g[0] == "0")
    Y = np.array([K.rollup(np.array([x for _, _, x in rows[g]]))[0] for g in names])
    Y -= np.nanmean(Y, 1, keepdims=True)
    Y -= np.array([K.mode(Y[:, j]) for j in range(Y.shape[1])])
    cond = {c: [i for i, r in enumerate(runs) if design[r] == c] for c in amount}
    return dict(Y=Y, names=[g[1] for g in names], peptides=[[(p, x) for _, p, x in rows[g]] for g in names],
                species=np.array([species(g[1]) for g in names]), cond=cond, contrasts=E.itertools.combinations(amount, 2),
                sign=defaultdict(lambda: 1), counts=np.array([len({p for _, p, x in rows[g] if np.isfinite(x).any()}) for g in names]))


def measure(d, amount):
    d["contrasts"] = list(d["contrasts"])
    out = {}
    for label, arm, lfc in (("welch", "1 welch", 0.0), ("treat", "2 moderated", E.LFC)):
        res = [E.run_arm(arm, d, d["cond"], d["cond"][a], d["cond"][b], lfc) for a, b in d["contrasts"]]
        r = E.judge(d, res)
        err = [abs(e - np.log2(amount[b] / amount[a])) for (a, b), (i, eff, _) in zip(d["contrasts"], res)
               for e, s in zip(eff, d["species"][i]) if s in ("YEAST", "ECOLI")]
        out[label] = dict(human=r["human"], calls=r["calls"], share=r["human"] / max(r["calls"], 1), true=sum(r["true"]), err=np.median(err))
    out["splits"] = E.splits(d, "1 welch")
    var, _ = E.T.residual_variance(d["Y"], d["cond"])
    out["spread"] = np.sqrt(np.nanmedian(var[d["counts"] >= 2]))
    return out


def average(ms):
    first = ms[0]
    mean = lambda f: float(np.mean([f(m) for m in ms]))  # noqa: E731
    return {**{t: {k: mean(lambda m: m[t][k]) for k in first[t]} for t in ("welch", "treat")},
            "splits": (mean(lambda m: m["splits"][0]), mean(lambda m: m["splits"][1])), "spread": mean(lambda m: m["spread"])}


def one_file(key, shuffle):
    text = io.StringIO()
    with contextlib.redirect_stdout(text):
        import pickle
        kind = key.rstrip("012")
        diag = kind + key[len(kind):].replace("0", "")
        design = pickle.load(open(K.HERE / f"{diag}.pkl", "rb"))["design"]
        runs, rows, groups, assign, _ = read_rows(key)
        cand, twins, missing, _ = candidates(key, {f for r in rows.values() for f, _, _ in r}, groups, assign)
        kept, (retried, landed), control, n = refit(rows, lambda f: cand.get(f, []))
        _, moved, _, _, _ = read_rows(f"{key}.reassign")
        names = sorted({g[1] for r in (rows, moved) for g in r if g[0] == "0"})
        label = dict(zip(names, (lambda s: np.random.default_rng(0).permutation(s) if shuffle else s)([K.sp([g]) for g in names])))
        make = lambda r: dataset(r, runs, design, AMOUNT[kind], label.get)  # noqa: E731
        base = make(rows)
        want = E.development(diag)
        # The table is rounded, which can move the mode of a run by about 0.002; proteins agree within 1e-5.
        assert (np.isnan(base["Y"]) == np.isnan(want["Y"])).all(), "baseline has other values than the archive"
        gap = base["Y"] - want["Y"]
        offset = np.nanmedian(gap, 0)
        assert np.abs(offset).max() < 5e-3 and np.nanmax(np.abs(gap - offset)) < 1e-4, "baseline differs from the archived ratio abundance"
        arms = {"1 baseline": measure(base, AMOUNT[kind]), "2 drop only": measure(make(kept), AMOUNT[kind]),
                "3 drop + retry": measure(make(retried), AMOUNT[kind]), "4 profile-reassign": measure(make(moved), AMOUNT[kind]),
                "5 control, 5 draws": average([measure(make(c), AMOUNT[kind]) for c, _ in control])}
        print(f"\n== {key}: {n['features']} features, {n['dropped']} dropped, {n['retried']} with a next-best candidate; {n['blocked']} candidates skipped and {n['collisions']} retries lost because the peptide was taken; {twins} ambiguous and {missing} unlisted features")
        for what, l in [("retry", landed), *[(f"control {i + 1}", c[1]) for i, c in enumerate(control)]]:
            t = [l.get((s, k), 0) for k in "01" for s in ("accepted", "tried")]
            print(f"  {what}: accepted on targets {t[0]}/{t[1]}, on decoys {t[2]}/{t[3]}")
        for name, m in arms.items():
            w, t = m["welch"], m["treat"]
            print(f"  {name:20s} Welch: human {w['human']:.4g}/{w['calls']:.4g} = {w['share']:.1%}, true {w['true']:.4g}, error {w['err']:.3f}"
                  f" | treat 1.2: {t['human']:.4g}/{t['calls']:.4g} = {t['share']:.1%}, true {t['true']:.4g}"
                  f" | same-condition calls {m['splits'][0]:.4g}/{m['splits'][1]:.4g}, within-condition SD {m['spread']:.4f}")
    return arms, text.getvalue()


def label_free(key):
    """Second candidates of the dropped features and of all quantified features. No species."""
    _, rows, groups, assign, _ = read_rows(key)
    own = {f: p for r in rows.values() for f, p, _ in r}
    cand, _, _, seen = candidates(key, set(own), groups, assign)
    n = refit(rows, lambda f: cand.get(f, []))[3]
    lines = [f"== {key}: {n['features']} features, {n['dropped']} dropped, {n['retried']} left for one retry"]
    for name, fs in (("dropped features", n["dropped_features"]), ("all features", set(own))):
        gate, near, tie, decoy = [], [], [], []
        for f in sorted(fs):
            other = sorted(x for x in seen.get(f, []) if x[1] != own[f])
            gate.append(len(other))
            close = [x for x in other if x[0] <= DEVIATION]
            near.append(len(close))
            if close:
                tie.append(sum(x[0] <= close[0][0] + 1 for x in close))
                decoy.append(close[0][2] == "1")
        q = lambda x: "/".join(f"{v:.0f}" for v in np.percentile(x, [25, 50, 75]))  # noqa: E731
        lines.append(f"  {name}: any second candidate inside the gate {np.mean(np.array(gate) > 0):.1%}, with deviation up to {DEVIATION:.0f} {np.mean(np.array(near) > 0):.1%}; "
                     f"number (quartiles) {q(gate)} and {q(near)}; within 1 of the next-best {q(tie)}; next-best is a decoy {np.mean(decoy):.1%}")
    return "\n".join(lines)


def beats(a, b):
    a, b = a["welch"], b["welch"]
    return a["share"] < b["share"] and a["true"] >= b["true"] and round(a["err"], 3) <= round(b["err"], 3)


def selftest():
    rng = np.random.default_rng(1)
    for n, hole in ((4, 0), (5, 0.2), (12, 0.3), (30, 0.1), (6, 0.6)):
        L = rng.normal(0, 1, (n, 12))
        L[rng.random(L.shape) < hole] = np.nan
        want = np.array([K.rollup(np.delete(L, i, 0))[0] for i in range(n)])
        assert np.allclose(leave_one_out(L), want, equal_nan=True, atol=1e-9), (n, hole)
    # 60 proteins with own profiles; 10% of the features carry another protein's profile, and
    # for half of those the true owner is the next-best candidate, for the rest a random group.
    P = {("0" if g < 40 else "1", f"P{g}"): rng.normal(0, 0.5, 12) for g in range(60)}
    names, rows, truth, table = sorted(P), defaultdict(list), {}, {}
    for g in names:
        for j in range(10):
            f = (g, j)
            other = names[rng.integers(60)]
            wrong = rng.random() < 0.1 and other != g
            truth[f] = other if wrong else g
            rows[g].append((f, f"{g[1]}_{j}", P[truth[f]] + rng.normal(0, 0.1, 12)))
            right = wrong and rng.random() < 0.5
            table[f] = [(rng.random() * 9, f"x{g[1]}_{j}", other if right else names[rng.integers(60)])]
    kept, (retried, landed), control, n = refit(dict(rows), lambda f: table[f])
    bad = {f for f, o in truth.items() if o != f[0]}
    out = {f for r in rows.values() for f, _, _ in r} - {f for r in kept.values() for f, _, _ in r}
    good = sum(truth[f] == g for g, r in retried.items() for f, p, _ in r if p[0] == "x")
    print(f"planted wrong features {len(bad)}, dropped {len(out)} of which wrong {len(out & bad)}; retry accepted {sum(v for k, v in landed.items() if k[0] == 'accepted')}, to the true owner {good}")
    print("control accepted", [sum(v for k, v in c[1].items() if k[0] == "accepted") for c in control])
    assert len(out & bad) >= 0.9 * len(bad) and good >= 0.3 * len(bad)
    fs = [f for r in retried.values() for f, _, _ in r]
    assert len(fs) == len(set(fs)), "one feature, one peptide"
    # One feature per peptide: a taken peptide is skipped, a contested one goes to the closer match.
    a = names[0]
    lost = [f for g, r in rows.items() for f, _, _ in r if f not in {f for r in kept.values() for f, _, _ in r}][:2]
    held = kept[a][0][1]
    n = refit(dict(rows), lambda f: [(1.0, held, a)] if f in lost else [])[3]
    assert n["retried"] == 0 and n["blocked"] == sum(f[0] != a for f in lost)
    n = refit(dict(rows), lambda f: [(1.0 + lost.index(f), "new", names[-1])] if f in lost else [])[3]
    assert (n["retried"], n["collisions"]) == (1, 1), n
    print("self-test passed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shuffle", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--label-free", action="store_true")
    ap.add_argument("--files", nargs="+", default=FILES)
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if a.label_free:
        with ProcessPoolExecutor(3) as pool:
            print(*pool.map(label_free, a.files), sep="\n")
        return
    wins = defaultdict(int)
    with ProcessPoolExecutor(3) as pool:
        for key, (arms, text) in zip(a.files, pool.map(one_file, a.files, [a.shuffle] * len(a.files))):
            print(text, end="", flush=True)
            for name in ("2 drop only", "3 drop + retry", "4 profile-reassign"):
                b, c = beats(arms[name], arms["1 baseline"]), beats(arms[name], arms["5 control, 5 draws"])
                wins[name, "baseline"] += b
                wins[name, "control"] += c
                wins[name, "both"] += b and c
    if a.files == FILES:
        print("\nVERDICT (files of 6 in which the arm beats the baseline / the control / both)")
        for name in ("2 drop only", "3 drop + retry", "4 profile-reassign"):
            both = wins[name, "both"]
            print(f"  {name:20s} {wins[name, 'baseline']} / {wins[name, 'control']} / {both}" + (f": {'USEFUL' if both >= 5 else 'not useful'}" if name[0] == "3" else " (reported, not judged)"))


if __name__ == "__main__":
    main()
