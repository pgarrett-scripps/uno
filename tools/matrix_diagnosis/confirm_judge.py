#!/usr/bin/env python3
"""Judge ratio against sum abundance (confirmation.md). Written before the run.

  confirm_judge.py DESIGN.json DIR ..     one DIR per seed, holding sum/ and ratio/

DESIGN: {"contrasts": {name: {"high": [run part ..], "low": [..]}}, "extra": {..},
"truth": {species: log2 ratio}}. A run belongs if the part occurs in its column name."""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path.home() / "Repos/uno-lfq-paper/benchmark"))
import quantitative_metrics as Q  # noqa: E402
from quantitative_mapping import admitted, native_group_assignments, table  # noqa: E402

design = json.loads(Path(sys.argv[1]).read_text())
truth = design["truth"]


def load(folder):
    with open(folder / "abundance.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    runs = [c for c in rows[0] if c not in ("accession", "n_group_members", "group_members", "n_peptides")]
    lfq = list(table(folder / "lfq.tsv"))
    _, assign = native_group_assignments(lfq, admitted(folder / "proteins.tsv"))
    seen = defaultdict(set)
    for r in lfq:
        g = assign.get((r["decoy"], r["peptide"]))
        if g and g[0] == "0" and any(float(r[c]) > 0 for c in runs):
            seen[g[1]].add(r["peptide"])
    names = [r["accession"] for r in rows]
    return (runs, names, [Q.species(r["group_members"].split(";")) for r in rows],
            np.array([[float(r[c]) for c in runs] for r in rows]), [len(seen[n]) for n in names])


def columns(runs, parts):
    got = [i for i, r in enumerate(runs) if any(p in r for p in parts)]
    assert len(got) == len(parts), (parts, got)
    return got


def analyse(folder):
    """{method: {contrast: rows}} with rows (accession, species, log2 fold change, called)."""
    out, ident = {}, {}
    for method in ("sum", "ratio"):
        runs, names, species, values, peptides = load(folder / method)
        ident[method] = (folder / method / "proteins.tsv").read_bytes(), (folder / method / "lfq.tsv").read_bytes()
        logs = Q.normalize(values, 50)[0] if method == "sum" else Q.log_quantities(values)
        out[method] = {}
        for name, c in {**design["contrasts"], **design.get("extra", {})}.items():
            res = Q.contrast(logs, columns(runs, c["low"]), columns(runs, c["high"]), peptides)["rows"]
            out[method][name] = [(names[r["row"]], species[r["row"]], r["log2_fold_change"], r["significant"]) for r in res]
        print(f"  {method}: {len(names)} groups, {(values == 0).mean():.1%} of group values missing")
    assert ident["sum"] == ident["ratio"], "identifications differ between methods"
    return out


def tally(rows):
    human = sum(c and s == "HUMAN" for _, s, _, c in rows)
    true = sum(c and s in truth and f * truth[s] > 0 for _, s, f, c in rows)
    wrong_way = sum(c and s in truth and f * truth[s] < 0 for _, s, f, c in rows)
    err = np.median([abs(f - truth[s]) for _, s, f, _ in rows if s in truth])
    return human, human + true + wrong_way, true, err


def show(name, a, b):
    cell = " | ".join(f"human {h}/{n} = {h / max(n, 1):.1%}, true {t}, error {e:.3f}" for h, n, t, e in (a, b))
    print(f"  {name:12s} sum {cell.replace(' | ', ' | ratio ')}")


def judge(folder):
    print(f"\n{folder}")
    res = analyse(folder)
    pooled = {m: [r for c in design["contrasts"] for r in res[m][c]] for m in res}
    for c in res["sum"]:
        show(c, tally(res["sum"][c]), tally(res["ratio"][c]))
    for s in truth:
        one = {m: tally([r for r in pooled[m] if r[1] == s]) for m in pooled}
        print(f"  {s}: true calls {one['sum'][2]} > {one['ratio'][2]}, error {one['sum'][3]:.3f} > {one['ratio'][3]:.3f}")
    a, b = tally(pooled["sum"]), tally(pooled["ratio"])
    show("POOLED", a, b)
    names = sorted({r[0] for m in pooled for r in pooled[m]})
    at = {n: i for i, n in enumerate(names)}
    count = np.zeros((4, len(names)))  # per group: human and all calls, by method
    for k, m in enumerate(("sum", "ratio")):
        for n, s, _, called in pooled[m]:
            if called and (s == "HUMAN" or s in truth):
                count[2 * k, at[n]] += s == "HUMAN"
                count[2 * k + 1, at[n]] += 1
    rng, sims = np.random.default_rng(0), []
    for _ in range(4000):
        h0, n0, h1, n1 = count @ np.bincount(rng.integers(0, len(names), len(names)), minlength=len(names))
        sims.append((h1 / n1) / (h0 / n0) if h0 and n1 else np.inf)
    lo, hi = np.quantile(sims, [0.025, 0.975], method="nearest")
    marks = {"1 human share": hi < 1, "2 true calls": b[2] >= 0.95 * a[2], "3 ratio error": b[3] <= a[3] + 0.05}
    rel = (b[0] / max(b[1], 1)) / (a[0] / max(a[1], 1)) if a[0] else float("nan")
    print(f"  human share, ratio over sum: x{rel:.2f} ({lo:.2f}-{hi:.2f}); true calls x{b[2] / max(a[2], 1):.3f}; "
          f"error {b[3] - a[3]:+.3f};", ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in marks.items()))
    return all(marks.values()), a[0]


results = [judge(Path(p)) for p in sys.argv[2:]]
human = sorted(h for _, h in results)[len(results) // 2]
passed = sum(ok for ok, _ in results)
print(f"\n{passed} of {len(results)} seeds pass; human calls with sum in the median seed: {human}")
print("VERDICT:", "INCONCLUSIVE" if human < 20 else "PASS" if passed * 2 > len(results) else "FAIL")
