#!/usr/bin/env python3
"""Judge the moderated t with treat at 1.2-fold on ratio abundance (confirmation.md here).

  confirm_judge.py DESIGN.json DIR ..      one DIR per seed, holding sum/ and ratio/

DESIGN: {"groups": {name: [run part ..]}, "amounts": {species: {group: share}}, "pairs": [[a, b] ..]}.
For PXD030780 it runs only on seeds 0, 1 and 2 of the frozen run, and only if every frozen
file is unchanged. The runs of a group are the replicates. True log2 ratios are amount b over amount a.
A call is true if its species changes and the sign is right. Mixed-species groups are left out."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(Path.home() / "Repos/uno-lfq-paper/benchmark")]
import confirm_run as R0  # noqa: E402
import moderated_tests as T  # noqa: E402
import quantitative_metrics as Q  # noqa: E402
from quantitative_mapping import admitted, native_group_assignments, table  # noqa: E402

np.seterr(all="ignore")
LFC, LEVEL, DRAWS = np.log2(1.2), 0.05, 4000
SHARE, KEEP, LARGE, FEWEST = 0.05, 0.85, np.log2(1.5) - 1e-9, 20
ARMS = ("sum, Welch", "ratio, Welch", "ratio, treat")


def load(folder):
    with open(folder / "abundance.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    runs = [c for c in rows[0] if c not in ("accession", "n_group_members", "group_members", "n_peptides")]
    lfq = list(table(folder / "lfq.tsv"))
    _, assign = native_group_assignments(lfq, admitted(folder / "proteins.tsv"))
    seen = {}
    for r in lfq:
        g = assign.get((r["decoy"], r["peptide"]))
        if g and g[0] == "0" and any(float(r[c]) > 0 for c in runs):
            seen.setdefault(g[1], set()).add(r["peptide"])
    return dict(runs=runs, names=[r["accession"] for r in rows],
                species=np.array([Q.species(r["group_members"].split(";")) or "MIXED" for r in rows]),
                values=np.array([[float(r[c]) for c in runs] for r in rows]),
                peptides=np.array([len(seen.get(r["accession"], ())) for r in rows]))


def compare(arm, Y, peptides, cond, a, b):
    """(tested groups, log2 change b over a, p, called) of one pair."""
    lo, hi = cond[a], cond[b]
    need = lambda c: max(2, int(np.ceil(2 * len(c) / 3)))  # noqa: E731
    i = np.flatnonzero((np.isfinite(Y[:, lo]).sum(1) >= need(lo)) & (np.isfinite(Y[:, hi]).sum(1) >= need(hi)) & (peptides >= 2))
    if arm.endswith("treat"):
        d, se, df = T.moderated(Y[i], cond, lo, hi)
        p = T.pvalue(d, se, df, LFC)
    else:
        d, se, df = T.welch(Y[i], cond, lo, hi)
        p = T.pvalue(d, se, df)
    called = Q.bh(p) <= LEVEL
    if not arm.endswith("treat"):  # our Welch must be the archived one
        old = {r["row"]: r["significant"] for r in Q.contrast(Y, lo, hi, peptides.tolist())["rows"]}
        assert old == dict(zip(i.tolist(), called.tolist())), "Welch differs from the archived test"
    return i, d, p, called


def judge(folder, design):
    print(f"\n{folder}")
    data = {m: load(folder / m) for m in ("sum", "ratio")}
    for f in ("proteins.tsv", "lfq.tsv"):
        assert (folder / "sum" / f).read_bytes() == (folder / "ratio" / f).read_bytes(), "identifications differ"
    logs = {"sum": Q.normalize(data["sum"]["values"], 50)[0], "ratio": Q.log_quantities(data["ratio"]["values"])}
    n = len(data["ratio"]["names"])
    pairs = [tuple(p) for p in design["pairs"]]
    truth = {(s, *p): np.log2(share[p[1]] / share[p[0]]) for s, share in design["amounts"].items() for p in pairs}
    R = {}
    for arm in ARMS:
        x = data[arm.split(",")[0]]
        cond = {g: [i for i, r in enumerate(x["runs"]) if any(p in r for p in parts)] for g, parts in design["groups"].items()}
        assert all(len(cond[g]) == len(parts) for g, parts in design["groups"].items()), cond
        for a, b in pairs:
            i, d, p, called = compare(arm, logs[arm.split(",")[0]], x["peptides"], cond, a, b)
            s = x["species"][i]
            t = np.array([truth.get((k, a, b), 0.0) for k in s])
            R[arm, a, b] = dict(i=i, d=d, p=p, called=called, species=s, truth=t, human=s == "HUMAN", right=t * d > 0,
                                counts=(s == "HUMAN") | (t != 0))

    def total(arm, f, which=pairs):
        return sum(int(f(R[arm, a, b]).sum()) for a, b in which)
    human = lambda r: r["called"] & r["human"]  # noqa: E731
    calls = lambda r: r["called"] & r["counts"]  # noqa: E731
    true = lambda r: r["called"] & r["right"]  # noqa: E731
    large = lambda r: true(r) & (np.abs(r["truth"]) >= LARGE)  # noqa: E731
    for arm in ARMS:
        print(f"  {arm}")
        for a, b in pairs:
            r, w = R[arm, a, b], [(a, b)]
            parts = "; ".join(f"{s} x{2 ** truth[s, a, b]:.2f}: true {int((true(r) & (r['species'] == s)).sum())} of {int((r['species'] == s).sum())}, "
                              f"wrong way {int((r['called'] & (r['species'] == s) & ~r['right']).sum())}, median error {np.median(np.abs(r['d'] - r['truth'])[r['species'] == s]):.3f}"
                              for s in design["amounts"])
            print(f"    {b}/{a}: human {total(arm, human, w)}/{total(arm, calls, w)} = {total(arm, human, w) / max(total(arm, calls, w), 1):.1%}, "
                  f"median human change {np.median(r['d'][r['human']]):+.3f}; {parts}")
        bands = [("under 1.2", 0, np.log2(1.2) - 1e-9), ("1.2 to 1.5", np.log2(1.2) - 1e-9, LARGE), ("1.5 and more", LARGE, np.inf)]
        text = []
        for name, lo, hi in bands:
            in_band = lambda r, lo=lo, hi=hi: (np.abs(r["truth"]) >= lo) & (np.abs(r["truth"]) < hi) & (r["truth"] != 0)  # noqa: E731
            text.append(f"{name}: {total(arm, lambda r: true(r) & in_band(r))} of {total(arm, in_band)}")
        print(f"    POOLED human {total(arm, human)}/{total(arm, calls)} = {total(arm, human) / max(total(arm, calls), 1):.1%}; true calls by true ratio {'; '.join(text)}")
    # Human share at Welch's number of true calls, pair by pair (human first within ties).
    h2 = n2 = 0
    reached = True
    for a, b in pairs:
        want = int(true(R["ratio, Welch", a, b]).sum())
        r = R["ratio, treat", a, b]
        o = np.lexsort((~r["human"], r["p"]))
        o = o[r["counts"][o]]
        hit = np.flatnonzero(np.cumsum(r["right"][o]) >= want)
        if want and not len(hit):
            reached = False
        elif want:
            h2, n2 = h2 + int(r["human"][o][:hit[0] + 1].sum()), n2 + int(hit[0]) + 1
    print(f"    treat at Welch's number of true calls: {f'human {h2}/{n2} = {h2 / max(n2, 1):.1%}' if reached else 'not reached in every pair'}")

    per = np.zeros((4, n))
    for k, arm in enumerate(ARMS[1:]):
        for a, b in pairs:
            r = R[arm, a, b]
            np.add.at(per[2 * k], r["i"], human(r))
            np.add.at(per[2 * k + 1], r["i"], calls(r))
    rng, sims = np.random.default_rng(0), []
    for _ in range(DRAWS):
        hw, nw, ht, nt = per @ np.bincount(rng.integers(0, n, n), minlength=n)
        sims.append((ht / nt) / (hw / nw) if hw and nt else (0.0 if not ht else np.inf))
    low, high = np.quantile(sims, [0.025, 0.975], method="nearest")
    hw, nw, ht, nt = per.sum(1)
    share, base = ht / max(nt, 1), hw / max(nw, 1)
    kept = total("ratio, treat", large) / max(total("ratio, Welch", large), 1)
    marks = {"1 human share": nt > 0 and share <= SHARE, "2 below Welch": nt > 0 and (ht == 0 or high < 1), "3 true calls": kept >= KEEP}
    print(f"  JUDGED: human share {base:.1%} > {share:.1%} (limit {SHARE:.0%}), ratio {share / base if base else float('nan'):.2f} ({low:.2f}-{high:.2f}); "
          f"true calls at 1.5 and more x{kept:.3f} (limit {KEEP}); " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in marks.items()))
    return all(marks.values()), int(hw)


def main(design, *folders):
    if Path(design).name == "design_PXD030780.json" or any(R0.OUT in Path(f).resolve().parents for f in folders):
        want = [(R0.OUT / f"seed{s}").resolve() for s in (0, 1, 2)]
        if [Path(f).resolve() for f in folders] != want or Path(design).resolve() != HERE / "design_PXD030780.json":
            sys.exit(f"PXD030780 is judged once, with its own design, on exactly {[str(w) for w in want]}")
        R0.verify()
    design = json.loads(Path(design).read_text())
    results = [judge(Path(f), design) for f in folders]
    fewest, passed = sorted(h for _, h in results)[len(results) // 2], sum(ok for ok, _ in results)
    print(f"\n{passed} of {len(results)} seeds pass; human calls with Welch in the median seed: {fewest}")
    print("VERDICT:", "INCONCLUSIVE" if fewest < FEWEST else "PASS" if 2 * passed > len(results) else "FAIL")


if __name__ == "__main__":
    main(*sys.argv[1:])
