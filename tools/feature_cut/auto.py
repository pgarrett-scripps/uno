#!/usr/bin/env python3
"""auto.py: can uno choose the intensity cut itself? Stage 1, finished searches only. Design and marks:
agent-teams/projects/uno/notes/2026-12-26-automatic-cut.md. Tests on made-up tables: test_auto.py.

Readings fixed before any result was computed:
- a rule counts all target groups at uno's q (what uno itself can see), in set B with groups of mixed species too;
  depths and estimates leave those out in B, as harm.py does.
- ties go to the first of base, t200, t100, t50; so base is chosen when every list is empty.
- a pooled estimate pools the reported lists of one seed over all units of the set; median over the three seeds.
- judged: chosen with seed s, reported with seed s+1. 'same seed' is printed without a mark.
- ceiling: the largest entrapment depth at 5% in the reported seed itself.
- random: mean of the ratios over the choices; its estimate pools the lists of all choices.
- a ratio with denominator 0 is numerator / 1, and 0 / 0 is 1 (lead, before the run).
- mark 5 (lead, before the run): judged ratio at least 0.90 in at least 4 of 5 (A), 20 of 25 (C), 29 of 36 (B) units.
- A Alpha_01 has only seed 0 of base and t100: shown with the same seed, no seed shift."""
import csv
import statistics as st

import evaluate as V
import harm as H
from confirm import OUT as PXD
from confirm import RUNS as PXD_RUNS

SEEDS, FOUR, TWO = (0, 1, 2), ("base", "t200", "t100", "t50"), ("base", "t100")
FAIMS, SHOWN = "faims_LUM2_05433_VG", "A_Sample_Alpha_01"
RULES = {"R1": 0.01, "R2": 0.05}


def own(path):
    with open(path) as fh:
        q = [float(r["q_value"]) for r in csv.DictReader(fh, delimiter="\t") if r["decoy"] == "0"]
    return {x: sum(v <= x for v in q) for x in RULES.values()}


def long_run(base):
    """A and C, through evaluate.load"""
    d = V.load(base)
    return dict(own=own(f"{base}.proteins.tsv"), n1=d["n"], d2=d["at"][0.02][0], d5=d["depth"], false=d["arath"], total=d["n"])


def short_run(arm, kind, name, seed):
    """B, through harm.depths; n1 = human groups"""
    d = H.depths(arm, kind, name, seed)
    return dict(own=own(H.OUT / f"search/{arm}.{kind}.{name}.{seed}.tsv"), n1=d["human"], d2=d[0.02], d5=d[0.05], false=d["yeast"], total=d["human"])


def factor(name):
    return H.INP["n_human"] / H.INP["n_yeast"] if name == "B" else V.FACTOR


def choose(records, level):
    """records: {cut: record}, most features first; max keeps the first of equals"""
    return max(records, key=lambda a: records[a]["own"][level])


def policies(arms):
    """name -> function (records of a unit, reported seed) -> [(cut, seed)] whose results are averaged"""
    at = lambda u, s: {a: u[a, s] for a in arms}
    p = {}
    for rule, level in RULES.items():
        p[rule] = lambda u, s, x=level: [(choose(at(u, (s - 1) % 3), x), s)]
        p[f"{rule} same seed"] = lambda u, s, x=level: [(choose(at(u, s), x), s)]
    p["always base"] = lambda u, s: [("base", s)]
    p["always t100"] = lambda u, s: [("t100", s)]
    p["ceiling"] = lambda u, s: [(max(arms, key=lambda a: u[a, s]["d5"]), s)]
    p["random"] = lambda u, s: [(a, s) for a in arms]
    p["base, next seed"] = lambda u, s: [("base", (s + 1) % 3)]
    return p


def quotient(x, ref):
    return x / ref if ref else x or 1


def ratio(u, pick, key, ref):
    """median over the reported seeds of reported / reference in the same seed"""
    return st.median(st.mean(quotient(u[c][key], u[ref, s][key]) for c in pick(u, s)) for s in SEEDS)


def pooled(units, pick, f):
    out = []
    for s in SEEDS:
        got = [u[c] for u in units.values() for c in pick(u, s)]
        out.append(f * sum(r["false"] for r in got) / max(1, sum(r["total"] for r in got)))
    return out


def read():
    sets = {"A": (FOUR, "t100", {r: {(a, s): long_run(V.at(a, s, r, V.ROOT)) for a in FOUR for s in SEEDS} for r in V.RUNS}),
            "B": (TWO, "base", {(k, n): {(a, s): short_run(a, k, n, s) for a in TWO for s in SEEDS} for k in H.INPUTS for n in H.FILES}),
            "C": (TWO, "t100", {r: {(a, s): long_run(PXD / f"search/{a}/seed{s}/{r}") for a in TWO for s in SEEDS} for r in PXD_RUNS})}
    return sets, {a: long_run(V.at(a, 0, SHOWN, V.ROOT)) for a in TWO}


def label(u):
    return " ".join(u) if isinstance(u, tuple) else u


def judge(sets, shown):
    med, results = st.median, {}
    for name, (arms, ref, units) in sets.items():
        pol = policies(arms)
        print(f"\nSET {name}: {len(units)} units, choices {', '.join(arms)}; ratios to {ref}")
        print("unit | target groups at uno's q <= 1%, then <= 5%, seeds 0 1 2 per cut | chosen with seed 0 1 2, R1, R2 | judged ratio own 1%, depth 2%, depth 5%: R1; R2")
        for k, u in units.items():
            lists = " ; ".join(" ".join(f"{a} " + "/".join(str(u[a, s]["own"][x]) for s in SEEDS) for a in arms) for x in RULES.values())
            chosen = " ; ".join(" ".join(pol[f"{r} same seed"](u, s)[0][0] for s in SEEDS) for r in RULES)
            print(f"  {label(k):29} | {lists} | {chosen} | " + " ; ".join(" ".join(f"{ratio(u, pol[r], x, ref):.3f}" for x in ("n1", "d2", "d5")) for r in RULES))
        print("  how often chosen (units x 3 seeds); units where the three seeds agree")
        for r in RULES:
            c = [[pol[f"{r} same seed"](u, s)[0][0] for s in SEEDS] for u in units.values()]
            print(f"    {r}: " + ", ".join(f"{a} {sum(x.count(a) for x in c)}" for a in arms) + f"; agree {sum(len(set(x)) == 1 for x in c)} of {len(c)}")
        print(f"  policy: median over units (lowest unit) for own 1%{' human' if name == 'B' else ''}, depth 2%, depth 5% | pooled own-1% estimate per reported seed; median")
        for p, pick in pol.items():
            v = {x: {k: ratio(u, pick, x, ref) for k, u in units.items()} for x in ("n1", "d2", "d5")}
            e = pooled(units, pick, factor(name))
            results[name, p] = v, med(e)
            print(f"    {p:16} " + "  ".join(f"{med(x.values()):.3f} ({min(x.values()):.3f})" for x in v.values()) + " | " + " ".join(f"{x:.3%}" for x in e) + f"; {med(e):.3%}")
        if name == "B":
            loads = list(dict.fromkeys(f["load"] for f in H.FILES.values()))
            print("  depth at 2% / 5% per load group, median of units: " + ", ".join(loads))
            for p in pol:
                v = results["B", p][0]
                print(f"    {p:16} " + "  ".join("/".join(f"{med(v[x][k] for k in units if H.FILES[k[1]]['load'] == g):.3f}" for x in ("d2", "d5")) for g in loads))
            print("  FAIMS file, depth at 2% / 5%: " + ", ".join(H.INPUTS))
            for p in pol:
                print(f"    {p:16} " + "  ".join("/".join(f"{results['B', p][0][x][k, FAIMS]:.3f}" for x in ("d2", "d5")) for k in H.INPUTS))
    print(f"\n{SHOWN}, shown only, seed 0 for choice and report: " + "; ".join(f"{a} own 1% {x['own'][0.01]}, own 5% {x['own'][0.05]}, depth 2% {x['d2']}, 5% {x['d5']}" for a, x in shown.items()) +
          "; chosen: " + ", ".join(f"{r} {choose(shown, x)}" for r, x in RULES.items()))
    print("\nZERO CASES: lists with 0 target groups; reference values of 0 (ratio = reported / 1; 0 / 0 = 1)")
    zero = [f"{n} {label(k)} {a} seed {s}: 0 groups at uno's q <= {x:.0%}" for n, (_, _, us) in sets.items() for k, u in us.items() for (a, s), d in u.items() for x in RULES.values() if not d["own"][x]]
    zero += [f"{n} {label(k)} reference {ref} seed {s}: {t} is 0" for n, (_, ref, us) in sets.items() for k, u in us.items() for s in SEEDS
             for x, t in (("n1", "own 1%"), ("d2", "depth 2%"), ("d5", "depth 5%")) if not u[ref, s][x]]
    print("\n".join("  " + z for z in zero) or "  none")
    print("\nMARKS (chosen with seed s, reported with seed s+1)")
    passed = {}
    for r in RULES:
        b, m = results["B", r][0], []
        for x, t in (("n1", "own 1%"), ("d5", "depth 5%")):
            m += [(1, f"{n} {t} to t100", med(results[n, r][0][x].values()), 0.97, True) for n in "AC"]
        m += [(2, f"B {t} to base, all units", med(b[x].values()), 0.98, True) for x, t in (("d2", "depth 2%"), ("d5", "depth 5%"))]
        m += [(2, f"B depth 5% to base, load {g}", med(v for k, v in b["d5"].items() if H.FILES[k[1]]["load"] == g), 0.95, True) for g in dict.fromkeys(f["load"] for f in H.FILES.values())]
        m += [(3, f"FAIMS {k} {t} to base", b[x][k, FAIMS], 0.95, True) for k in H.INPUTS for x, t in (("d2", "depth 2%"), ("d5", "depth 5%"))]
        m += [(4, f"{n} pooled own-1% estimate", results[n, r][1], 0.015, False) for n in "AC"]
        m += [(4, "B pooled own-1% estimate", results["B", r][1], 1.10 * results["B", "always base"][1], False)]
        for n, x, t, least in (("A", "n1", "own 1%", 4), ("A", "d5", "depth 5%", 4), ("C", "n1", "own 1%", 20), ("C", "d5", "depth 5%", 20), ("B", "d5", "depth 5%", 29)):
            v = results[n, r][0][x].values()
            m.append((5, f"{n} {t}, units of {len(v)} with a ratio of at least 0.90", sum(y >= 0.90 for y in v), least, True))
        good = {}
        for i, t, v, limit, least in m:
            ok = v >= limit if least else v <= limit
            good[i] = good.get(i, True) and ok
            print(f"  {r} {i} {'pass' if ok else 'FAIL'}  {t}: {v:.5f} (at {'least' if least else 'most'} {limit:.5f})")
        passed[r] = all(good.values())
        print(f"  {r}: " + ", ".join(f"mark {i} {'pass' if ok else 'FAIL'}" for i, ok in good.items()) + f" -> {'PASS' if passed[r] else 'FAIL'}\n")
    both = [r for r in RULES if passed[r]]
    if len(both) == 2:
        one, two = (med(results["C", r][0]["n1"].values()) for r in RULES)
        both = ["R2" if two > 1.01 * one else "R1"]
        print(f"both pass; own-1% ratio on C {one:.4f}, {two:.4f}")
    print("VERDICT:", f"PASS, {both[0]}" if both else "FAIL, both rules are closed")
    return passed, results


if __name__ == "__main__":
    judge(*read())
