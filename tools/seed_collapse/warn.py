#!/usr/bin/env python3
"""warn.py choose | check: question 3, a number in uno's own log that tells a collapsed search (candidates a-h in hypotheses.md).

choose  on the searches of questions 1, 2 and 4 without 200pg; swaps of the first curve are left out, since their log describes the curve
        that was replaced. Prints every candidate, writes warn.json. Bad side = the side of the threshold with the higher share of bad searches.
check   once, on finished searches not used by choose. Bad = own-1% groups under half of the best seed of the run and table."""
import csv
import json
import re
import sys
from pathlib import Path

E = Path.home() / "Repos/uno-next/experiments"
D, F, HERE = E / "seed_collapse", E / "feature_cut", Path(__file__).resolve().parent
NAMES = {"a": "RANSAC inliers", "b": "inliers / anchors", "c": "most proteins after an RT stage", "d": "bootstrap proteins", "e": "classifier: conf_mean - DECOY_mean",
         "f": "training peptides", "g": "a recovery was needed (1 = yes)", "h": "proteins after the RT stages / final proteins"}


def groups(path):
    with open(path) as fh:
        return sum(r["decoy"] == "0" and float(r["q_value"]) <= 0.01 for r in csv.DictReader(fh, delimiter="\t"))


def numbers(log):
    t = Path(log).read_text()
    get = lambda p: [tuple(map(float, x)) if isinstance(x, tuple) else float(x) for x in re.findall(p, t)]  # noqa: E731
    boot, inl = get(r"mass-anchor bootstrap: (\d+) confident target proteins, (\d+) anchor"), get(r"RT calibration: (\d+) RANSAC inliers")
    stage = max(get(r"(?:candidate \(sigma x\S+\):|RT sigma floor \S+:) (\d+) confident"), default=0)
    ml, final = get(r"conf_mean=(\S+) dim_mean=\S+ DECOY_mean=(\S+) \(conf=(\d+)"), get(r"proteins: (\d+) target at 1%")[-1]
    a = inl[0] if inl else 0
    return dict(a=a, b=a / max(boot[0][1], 1), c=stage, d=boot[0][0], e=max((x - y for x, y, _ in ml), default=0), f=max((n for *_, n in ml), default=0),
                g=float("original search has no reported" in t), h=stage / max(final, 1))


def used():
    out = {}
    for d in sorted(D.glob("*.*.*")):
        kind, run, *rest = d.name.split(".")
        if kind in ("q1", "q4", "swap") and run != "200pg" and "curve" not in d.name and (d / "ok").exists():
            out[d.name] = (("t100 " if kind == "q4" or run in ("C02", "C04") else "base ") + run, kind != "swap", groups(d / "proteins.tsv"), numbers(d / "log"))
    best = {}
    for run, original, n, _ in out.values():
        if original:
            best[run] = max(best.get(run, 0), n)
    return [(k, n < best[run] / 2, v) for k, (run, _, n, v) in out.items()]


def choose():
    data = used()
    bad = sum(b for _, b, _ in data)
    print(f"{len(data)} searches, {bad} bad")
    table = []
    for c in NAMES:
        x = sorted((v[c], b) for _, b, v in data)
        cuts = sorted({v for v, _ in x})
        for lo, hi in zip(cuts, cuts[1:]):
            t = (lo + hi) / 2
            for low in (True, False):
                hit = sum(b for v, b in x if (v < t) == low)
                false = sum(not b for v, b in x if (v < t) == low)
                table.append((hit / bad / 2 + (1 - false / (len(x) - bad)) / 2, (hi - lo) / (abs(hi) + abs(lo)), c, t, low, hit, false))
    for c in NAMES:
        s, _, _, t, low, hit, false = max(r for r in table if r[2] == c)
        print(f"  {c} {NAMES[c]:46} balanced accuracy {s:.3f}: {'under' if low else 'over'} {t:.4g} finds {hit} of {bad}, false alarms {false} of {len(data) - bad}")
    _, _, c, t, low, *_ = max(table)
    (HERE / "warn.json").write_text(json.dumps(dict(candidate=c, name=NAMES[c], threshold=t, bad_if_under=low)) + "\n")
    print(f"chosen: {c}, {NAMES[c]}, bad if {'under' if low else 'over'} {t:.4g}")
    for k, b, v in sorted(data, key=lambda r: r[2][c]):
        print(f"    {v[c]:8.4g} {'BAD ' if b else '    '} {k}")


def rest():
    done = {("base", r) for r in ("D01", "A05", "E04", "B04")} | {("t100", r) for r in ("D01", "A05", "E04", "C02", "C04")}
    for arm in ("base", "t100"):
        for r in [f"{g}0{i}" for g in "ABCDE" for i in range(1, 6)]:
            if (arm, r) not in done:
                yield f"PXD030780 {arm}", r, [F / f"pxd030780/search/{arm}/seed{s}/TechAE_{r}" for s in range(3)], ".proteins.tsv"
        for r in ("B_Sample_Alpha_01", "A_Sample_Beta_01", "B_Sample_Beta_01", "A_Sample_Gamma_01", "B_Sample_Gamma_01"):
            yield f"PXD028735 {arm}", r, [F / f"search/{arm}/seed{s}/LFQ_Orbitrap_DDA_Condition_{r}" for s in range(3)], ".proteins.tsv"
        for f in json.loads((E / "scoreboard/inputs.json").read_text())["files"]:
            for k in ("biosaur2", "koth"):
                yield f"short files {arm}", f"{k} {f['dataset']}", [F / f"harm/search/{arm}.{k}.{f['dataset']}.{s}" for s in range(3)], ".tsv"


def check():
    w = json.loads((HERE / "warn.json").read_text())
    print(f"{w['name']}, bad if {'under' if w['bad_if_under'] else 'over'} {w['threshold']:.4g}")
    out, notes = {}, []
    for name, run, bases, end in rest():
        n = [groups(f"{b}{end}") for b in bases]
        v = [numbers(f"{b}.log")[w["candidate"]] for b in bases]
        flag = [(x < w["threshold"]) == w["bad_if_under"] for x in v]
        o = out.setdefault(name, [0, 0, 0, 0, 0])
        if max(n) == 0:
            o[4] += 1
            notes.append(f"{name} {run}: every seed has 0 groups, flagged {sum(flag)} of 3")
            continue
        for s in range(3):
            bad = n[s] < max(n) / 2
            o[0] += bad
            o[1] += bad and flag[s]
            o[2] += not bad
            o[3] += not bad and flag[s]
            if bad != flag[s]:
                notes.append(f"{name} {run} seed {s}: {'MISSED' if bad else 'false alarm'}, value {v[s]:.4g}, groups {n[s]} of best {max(n)}")
    for k, (b, h, g, f, z) in out.items():
        print(f"  {k:18} bad {b:3}, found {h:3} | good {g:3}, false alarms {f:3}" + (f" | runs with 0 groups in every seed: {z}" if z else ""))
    print("\n".join("    " + x for x in notes))


if __name__ == "__main__":
    {"choose": choose, "check": check}[sys.argv[1]]()
