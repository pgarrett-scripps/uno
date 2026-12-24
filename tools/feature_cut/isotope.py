#!/usr/bin/env python3
"""isotope.py count | cut ARM IN OUT | submit | run ARM RUN SEED | judge | short tables|submit|judge   (isotope.md)"""
import json
import os
import subprocess
import sys
from pathlib import Path

HERE, E = Path(__file__).resolve().parent, Path.home() / "Repos/uno-next/experiments"
INS, ROOT, SEEDS = E / "instruments", E / "feature_cut/search", (0, 1, 2)
RUNS = [f"{x}_Sample_{y}_01" for x, y in (("B", "Alpha"), ("A", "Beta"), ("B", "Beta"), ("A", "Gamma"), ("B", "Gamma"))]
FULL = "LFQ_Orbitrap_DDA_Condition_"
ARMS = ("isoX", "both100", "t200isoX")
X = 0.87
sys.path[:0] = [str(HERE), str(HERE.parent / "instruments")]


def table(run):
    return INS / f"diag/features/orbitrap/{FULL}{run}/features.tsv"


def read(path):
    """the table as koth wrote it, plus: _i, _s, _ok (charge and scans), _t (kept by t100, as in cut.py), _t2 (the same with 200,000)"""
    import polars as pl
    d = pl.read_csv(path, separator="\t", infer_schema=False)
    d = d.with_columns(_i=pl.col("intensityApex").cast(pl.Float64), _s=pl.col("isotope_score").cast(pl.Float64),
                       _ok=(pl.col("charge").cast(pl.Float64) >= 2) & (pl.col("elution_profile").str.count_matches(",") >= 2))
    level = [d["_i"].sort(descending=True)[min(n, len(d)) - 1] for n in (100_000, 200_000)]
    return d.with_row_index("_row").with_columns(_t=pl.col("_ok") & (pl.col("_i") >= level[0]), _t2=pl.col("_ok") & (pl.col("_i") >= level[1]))


def keep(d, arm, x=X):
    """rows of one arm in file order; both100 ranks the features that pass charge and scans and keeps as many as t100"""
    import polars as pl
    ok, n = d.filter("_ok"), int(d["_t"].sum())
    if arm == "t100":
        return d.filter("_t")
    if arm == "isoX":
        return ok.filter(pl.col("_s") >= x)
    if arm == "t200isoX":
        return d.filter(pl.col("_t2") & (pl.col("_s") >= x))
    if arm != "both100":
        sys.exit(f"no arm {arm}")
    ok = ok.with_columns(_b=pl.col("_i").rank(descending=True) + pl.col("_s").rank(descending=True)).sort("_b", "_i", "_row", descending=[False, True, False])
    return ok.head(n).sort("_row")


def write(d, out):
    d.drop([c for c in d.columns if c.startswith("_")] + ["theoretical_pattern", "isotope_profile", "elution_profile", "hill_ids"]).write_csv(out, separator="\t", quote_style="never")


def count():
    import polars as pl
    data = {r: read(table(r)) for r in RUNS}
    target = pl.Series([int(d["_t"].sum()) for d in data.values()]).median()
    grid = {x / 100: pl.Series([len(keep(d, "isoX", x / 100)) for d in data.values()]).median() for x in range(80, 96)}
    best = min(grid, key=lambda x: abs(grid[x] - target))
    print(f"t100 keeps {target:.0f} in the median run; isoX keeps " + ", ".join(f"{x:.2f}: {n:.0f}" for x, n in grid.items()) + f"\nX = {best:.2f}; in the code {X:.2f}")
    print(f"{'run':18} {'all':>7} {'t100':>7} " + " ".join(f"{a:>8}" for a in ARMS) + "   shared with t100")
    for r, d in data.items():
        kept, t = {a: keep(d, a) for a in ARMS}, set(d.filter("_t")["_row"])
        print(f"{r:18} {len(d):7} {len(t):7} " + " ".join(f"{len(k):8}" for k in kept.values()) + "   " + " ".join(f"{len(t & set(k['_row'])):6}" for k in kept.values()))


def uv(*a):
    subprocess.run(list(map(str, ["uv", "run", "-q", "--no-project", "--with", "polars", "python", "-B", HERE / "isotope.py", *a])), check=True)


def run(arm, name, seed):
    """the command of search.sh"""
    base = ROOT / arm / f"seed{seed}" / f"{FULL}{name}"
    base.parent.mkdir(parents=True, exist_ok=True)
    if Path(f"{base}.ok").exists():
        return
    uv("cut", arm, table(name), f"{base}.features.tsv")
    env = {k: v for k, v in os.environ.items() if not k.startswith("UNO_")} | dict(UNO_RT_CACHE="0", UNO_IM_CACHE="0", RAYON_NUM_THREADS="8")
    cmd = [INS / "uno", "--features", f"{base}.features.tsv", "--config", HERE.parent / "instruments/profiles/bundled.toml", "--fasta", INS / "entrapment.fasta",
           "--seed", seed, "--out-proteins", f"{base}.proteins.tsv", "--out-lfq", f"{base}.lfq.tsv", "--out-peptide-scores", f"{base}.scores.tsv"]
    with open(f"{base}.log", "w") as log:
        subprocess.run(["/usr/bin/time", "-f", "%e s, %M kB", "-o", f"{base}.time", *map(str, cmd)], env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    subprocess.run(["gzip", "-f", f"{base}.scores.tsv"], check=True)
    Path(f"{base}.ok").touch()


def queue(jobs, todo, mem, est):
    if jobs.exists():
        sys.exit("already submitted")
    ids = []
    for title, cmd in todo:
        a = ["ajs", "submit", "--json", "--class", "background", "-c", "8", "-m", mem, "-t", "45m", "-p", "uno", "--meta", f"est={est}", "-T", f"uno isotope-score cut: {title}",
             "-d", "Does isotope_score choose the features to keep better than intensity", "--", sys.executable, *cmd]
        ids.append(json.loads(subprocess.run(list(map(str, a)), capture_output=True, text=True, check=True).stdout)["id"])
        jobs.write_text(" ".join(map(str, ids)) + "\n")
    print(len(ids), "jobs", ids[0], "to", ids[-1])


def submit():
    queue(ROOT.parent / "isotope_jobs", [(f"{a} {r} seed {s}", (HERE / "isotope.py", "run", a, r, s)) for s in SEEDS for r in RUNS for a in ARMS], "5G", "6m")


def judge():
    import evaluate as V
    import report as R
    med = V.med
    d = {(a, s, r): V.load(V.at(a, s, r)) for a in ("base", "t100", *ARMS) for s in SEEDS for r in RUNS}
    print("own-1% groups/ARATH, depth at 5%; seeds in order")
    for r in RUNS:
        for a in ("base", "t100", *ARMS):
            print(f"  {r:18} {a:8} " + "  ".join(f"{x['n']}/{x['arath']} {x['depth']}" for x in (d[a, s, r] for s in SEEDS)))

    def ratio(a, r, get, shift=0):
        return med([get(d[a, (s + shift) % 3, r]) / max(1, get(d["t100", s, r])) for s in SEEDS])
    print("\nratio to t100, median over runs [per run]: own 1% | depth at 5% | at 1%, 2%, 3% | pooled own-1% estimate (median seed)")
    res = {}
    for a in ("base", "t100", *ARMS):
        shift = 1 if a == "t100" else 0
        own, five = ([ratio(a, r, g, shift) for r in RUNS] for g in (lambda x: x["n"], lambda x: x["depth"]))
        low = [med([ratio(a, r, lambda x, v=v: x["at"][v][0], shift) for r in RUNS]) for v in (0.01, 0.02, 0.03)]
        e = [R.estimate([k for r in RUNS for k, _, _ in d[a, s, r]["own"]]) for s in SEEDS]
        res[a] = own, five, med([x[0] for x in e])
        f = lambda v: f"{med(v):.3f} [{' '.join(f'{x:.3f}' for x in v)}]"  # noqa: E731
        print(f"  {a:8} {f(own)} | {f(five)} | " + " ".join(f"{x:.3f}" for x in low) + " | " + "  ".join(f"{x[0]:.2%} ({x[1]:.2%}-{x[2]:.2%})" for x in e) + f"; {res[a][2]:.3%}" + ("  <- ratios: next seed of t100" if shift else ""))
    better = [a for a in ARMS if med(res[a][0]) >= 1.05 and med(res[a][1]) >= 1 and sum(x > 1 for x in res[a][0]) >= 4 and res[a][2] <= 0.015]
    own, five, e = res["isoX"]
    print("\nBETTER:", max(better, key=lambda a: med(res[a][0])) if better else "none", f"(passing: {', '.join(better) or 'none'})")
    print("AS GOOD, isoX, first part:", "holds, the short runs are searched" if med(own) >= 0.97 and med(five) >= 0.97 and e <= 0.015 else "FAIL")


def short(stage):
    """isoX on the 18 short runs, koth input; base is the harm check's"""
    import statistics as st

    import harm as H
    if stage == "tables":
        for n in H.FILES:
            d = read(H.source("koth", n))
            write(k := keep(d, "isoX"), H.OUT / f"tables/isoX.koth.{n}.tsv")
            print(n, len(d), int(d["_ok"].sum()), len(k))
    elif stage == "submit":
        queue(H.OUT / "isotope_jobs", [(f"isoX short run {n} seed {s}", (HERE / "harm.py", "run", "isoX", "koth", n, s)) for s in SEEDS for n in H.FILES], "3520M", "2m")
    else:
        d = {(a, n, s): H.depths(a, "koth", n, s) for a in ("base", "isoX") for n in H.FILES for s in SEEDS}
        loads = dict.fromkeys(f["load"] for f in H.FILES.values())
        bad = []
        for g in ("ALL", *loads):
            v = {x: st.median(st.median(d["isoX", n, s][x] / max(1, d["base", n, s][x]) for s in SEEDS) for n in H.FILES if g in ("ALL", H.FILES[n]["load"])) for x in H.LEVELS}
            print(f"  {g:10} isoX / base at 1, 2, 5%: " + "  ".join(f"{y:.4f}" for y in v.values()))
            bad += [f"{g} at {x:.0%}" for x in ((0.02, 0.05) if g == "ALL" else (0.05,)) if v[x] < (0.98 if g == "ALL" else 0.95)]
        print("SHORT RUNS:", "FAIL, " + ", ".join(bad) if bad else "PASS")


if __name__ == "__main__":
    stage, *arg = sys.argv[1:]
    {"count": count, "cut": lambda a, i, o: write(keep(read(i), a), o), "submit": submit, "run": run, "judge": judge, "short": short}[stage](*arg)
