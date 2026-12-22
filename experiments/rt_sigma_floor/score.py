#!/usr/bin/env python3
"""Score the RT-sigma floor arms with uno-paper's entrapment_data.py.

Base seed 0 is this build with no override. Base seeds 1-2 are the archived searches,
used only when every base seed-0 output is byte-identical to its archived counterpart.
Run with uno-paper/analysis/.venv/bin/python.
"""
import csv
import hashlib
import re
import statistics as st
import sys
from pathlib import Path

PAPER = Path.home() / "Repos/uno-paper"
sys.path.insert(0, str(PAPER / "analysis/scripts"))
import entrapment_data as E  # noqa: E402

OUT = Path(__file__).resolve().parent / "out"
ARMS = ("base", "abs005", "span2")
SEEDS = (0, 1, 2)
cases = {
    (r["dataset"], int(r["seed"])): r
    for r in csv.DictReader(open(PAPER / "figdata/current_build/cases.tsv"), delimiter="\t")
    if r["arm"] == "biosaur2" and int(r["seed"]) in SEEDS
}
files = sorted({d for d, _ in cases})
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()  # noqa: E731

same = [f for f in files if sha(OUT / f"base.{f}.0.tsv") == cases[f, 0]["output_sha256"]]
print(f"base seed 0 byte-identical to cases.tsv: {len(same)}/{len(files)}")
if len(same) != len(files):
    sys.exit(f"differs, archived seeds not usable: {sorted(set(files) - set(same))}")


def path(arm, f, s):
    if arm == "base" and s:
        p = cases[f, s]["output"]
        assert sha(p) == cases[f, s]["output_sha256"], p
        return p
    return OUT / f"{arm}.{f}.{s}.tsv"


def ml_sigmas(arm, f, s):
    p = OUT / f"{arm}.{f}.{s}.log"
    return [float(x) for x in re.findall(r"ML rt_sig ([\d.]+)", p.read_text())] if p.exists() else []


D = {}
for arm in ARMS:
    for f in files:
        for s in SEEDS:
            r = E.Run(f, "uno", s, str(path(arm, f, s)))
            h1, y1, e1 = r.at_reported(0.01)
            h5, y5, e5 = r.at_reported(0.05)
            D[arm, f, s] = dict(d1=r.depth_at_entrapment(0.01), d5=r.depth_at_entrapment(0.05),
                                h1=h1, y1=y1, e1=e1, h5=h5, y5=y5, e5=e5)
with open(OUT.parent / "per_search.tsv", "w") as fh:
    keys = ("d1", "d5", "h1", "y1", "e1", "h5", "y5", "e5")
    print("arm", "dataset", "seed", *keys, "ml_rt_sig", sep="\t", file=fh)
    for (a, f, s), v in D.items():
        print(a, f, s, *(f"{v[k]:.5g}" for k in keys),
              ",".join(f"{x:.3f}" for x in ml_sigmas(a, f, s)), sep="\t", file=fh)

med = lambda a, f, k: st.median(D[a, f, s][k] for s in SEEDS)  # noqa: E731
for name, group in (("DirectMS1", [f for f in files if not f.startswith("astral")]),
                    ("Astral", [f for f in files if f.startswith("astral")])):
    print(f"\n## {name}: three-seed medians, base / abs005 / span2")
    print("file | depth 1% | depth 5% | own-1% human | own-1% yeast | own-1% combined FDP")
    for f in group:
        cells = [" / ".join(f"{med(a, f, k):.0f}" for a in ARMS) for k in ("d1", "d5", "h1", "y1")]
        cells.append(" / ".join(f"{med(a, f, 'e1'):.3f}" for a in ARMS))
        print(f, *cells, sep=" | ")
    for a in ARMS[1:]:
        for k in ("d1", "d5"):
            m = [(med(a, f, k), med("base", f, k)) for f in group]
            p = [(D[a, f, s][k], D["base", f, s][k]) for f in group for s in SEEDS]
            wl = lambda x: f"{sum(u > v for u, v in x)}W {sum(u < v for u, v in x)}L {sum(u == v for u, v in x)}T"  # noqa: E731
            ratio = st.median(u / v for u, v in m if v)
            print(f"{a} {k}: files {wl(m)}, median ratio {ratio:.3f}; file-seed pairs {wl(p)}")
        for t in ("1", "5"):
            tot = lambda arm, k: sum(D[arm, f, s][k + t] for f in group for s in SEEDS)  # noqa: E731
            H, Y, h, y = tot(a, "h"), tot(a, "y"), tot("base", "h"), tot("base", "y")
            fdp = lambda h, y: y * (1 + E.SCALE) / (h + y)  # noqa: E731
            print(f"{a} own-{t}% list, summed: human {h}->{H}, yeast {y}->{Y}, combined FDP {fdp(h, y):.4f}->{fdp(H, Y):.4f}")
