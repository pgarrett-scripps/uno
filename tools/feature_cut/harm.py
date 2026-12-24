#!/usr/bin/env python3
"""harm.py tables | submit | run ARM INPUT DATASET SEED | evaluate   (harm.md)"""
import csv
import json
import os
import statistics as st
import subprocess
import sys
from pathlib import Path

HERE, E = Path(__file__).resolve().parent, Path.home() / "Repos/uno-next/experiments"
OUT, UNO, SEEDS, INPUTS, LEVELS = E / "feature_cut/harm", E / "instruments/uno", (0, 1, 2), ("biosaur2", "koth"), (0.01, 0.02, 0.05)
INP = json.loads((E / "scoreboard/inputs.json").read_text())
FILES = {f["dataset"]: f for f in INP["files"]}


def source(kind, name):
    f = FILES[name]
    return Path(f["biosaur2"]) if kind == "biosaur2" else OUT / "koth" / Path(f["raw"]).name.removesuffix(".mzML") / "features.tsv"


def tables():
    """base, clean and t100 tables of every file; counts of what each condition removes"""
    import polars as pl
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    counts = {}
    for kind in INPUTS:
        for name in FILES:
            d = pl.read_csv(source(kind, name), separator="\t", infer_schema=False)  # text stays as written
            num = lambda c: pl.col(c).cast(pl.Float64)  # noqa: E731, B023
            scans = pl.col("elution_profile").str.count_matches(",") + 1 if kind == "koth" else num("nScans")
            clean = (num("charge") >= 2) & (scans >= 3)
            level = d["intensityApex"].cast(pl.Float64).sort(descending=True)[min(100_000, len(d)) - 1]
            drop = [c for c in ("theoretical_pattern", "isotope_profile", "elution_profile", "hill_ids") if c in d.columns]
            t = {"base": d, "clean": d.filter(clean), "t100": d.filter(clean & (num("intensityApex") >= level))}
            for arm, x in t.items():
                x.drop(drop).write_csv(OUT / f"tables/{arm}.{kind}.{name}.tsv", separator="\t", quote_style="never")
            counts[f"{kind}.{name}"] = [len(t[a]) for a in ("base", "clean", "t100")]
            print(kind, name, counts[f"{kind}.{name}"], "charge 1:", len(d.filter(num("charge") < 2)), "under 3 scans:", len(d.filter(scans < 3)))
    (OUT / "counts.json").write_text(json.dumps(counts, indent=1))


def arms(kind, name, counts):
    _, clean, t100 = counts[f"{kind}.{name}"]
    return ("base", "t100") if clean == t100 else ("base", "t100", "clean")


def run(arm, kind, name, seed):
    out = OUT / f"search/{arm}.{kind}.{name}.{seed}"
    out.parent.mkdir(exist_ok=True)
    if Path(f"{out}.tsv").exists():
        return
    env = {k: v for k, v in os.environ.items() if not k.startswith("UNO_")}
    env.update(RAYON_NUM_THREADS="8", OMP_NUM_THREADS="8", OPENBLAS_NUM_THREADS="1", UNO_RT_CACHE="0", UNO_IM_CACHE="0")
    cmd = [UNO, "--features", OUT / f"tables/{arm}.{kind}.{name}.tsv", "--fasta", INP["fasta"], "--config", INP["config"],
           "--rt-model", INP["rt_model"], "--seed", seed, "--out-proteins", f"{out}.part"]
    with open(f"{out}.log", "w") as log:
        subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", f"{out}.time", *map(str, cmd)], env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    os.replace(f"{out}.part", f"{out}.tsv")


def submit():
    counts, jobs = json.loads((OUT / "counts.json").read_text()), OUT / "jobs"
    if jobs.exists():
        sys.exit("already submitted")
    ids = []
    for seed in SEEDS:
        for kind in INPUTS:
            for name in FILES:
                for arm in arms(kind, name, counts):
                    a = ["ajs", "submit", "--json", "--class", "background", "-c", "8", "-m", "4G", "-t", "30m", "-p", "uno", "--meta", "est=2m", "-T", f"uno harm check: {arm} {kind} {name} seed {seed}",
                         "-d", "Does the 100k feature cut hurt short runs", "--", sys.executable, HERE / "harm.py", "run", arm, kind, name, seed]
                    ids.append(json.loads(subprocess.run(list(map(str, a)), capture_output=True, text=True, check=True).stdout)["id"])
                    jobs.write_text(" ".join(map(str, ids)) + "\n")
    print(len(ids), "jobs", ids[0], "to", ids[-1])


def depths(arm, kind, name, seed):
    rows, own = [], [0, 0]
    with open(OUT / f"search/{arm}.{kind}.{name}.{seed}.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            y, h = "_YEAST" in r["accession"], "_HUMAN" in r["accession"]
            if r["decoy"] == "0" and y != h:
                rows.append((-float(r["binomial_score"]), h))
                own[y] += float(r["q_value"]) <= 0.01
    human = yeast = 0
    best = dict.fromkeys(LEVELS, 0)
    for _, h in sorted(rows):
        human, yeast = human + h, yeast + (not h)
        for x in LEVELS:
            if human and yeast * INP["n_human"] / INP["n_yeast"] / human <= x:
                best[x] = human
    return {**best, "human": own[0], "yeast": own[1]}


def evaluate():
    counts = json.loads((OUT / "counts.json").read_text())
    units = [(k, n) for k in INPUTS for n in FILES]
    d = {(a, *u, s): depths(a, *u, s) for u in units for a in arms(*u, counts) for s in SEEDS}
    ratio = lambda u, x, arm="t100": st.median(d[arm, *u, s][x] / max(1, d["base", *u, s][x]) for s in SEEDS)  # noqa: E731
    again = lambda u, x: st.median(d["base", *u, (s + 1) % 3][x] / max(1, d["base", *u, s][x]) for s in SEEDS)  # noqa: E731
    print("input dataset: features base, clean, t100 | depth base>t100 (median of seeds) and ratio at 1, 2, 5% | own-1% human, yeast summed over seeds")
    for u in units:
        line = [f"{st.median(d['base', *u, s][x] for s in SEEDS):.0f}>{st.median(d['t100', *u, s][x] for s in SEEDS):.0f} ({ratio(u, x):.3f})" for x in LEVELS]
        own = [f"{k} {sum(d['base', *u, s][k] for s in SEEDS)}>{sum(d['t100', *u, s][k] for s in SEEDS)}" for k in ("human", "yeast")]
        print(f"  {u[0]:8} {u[1]:20} {counts['.'.join(u)]} | " + "  ".join(line) + " | " + ", ".join(own))
    both = [u for u in units if ("clean", *u, 0) in d]
    print(f"\n{len(both)} units where the 100k removes anything beyond charge and scans: clean / base, t100 / base at 2% and 5%")
    for u in both:
        print(f"  {u[0]:8} {u[1]:20} 2%: {ratio(u, .02, 'clean'):.3f}, {ratio(u, .02):.3f}   5%: {ratio(u, .05, 'clean'):.3f}, {ratio(u, .05):.3f}")
    sets = {"ALL": units} | {f"load {g}": [u for u in units if FILES[u[1]]["load"] == g] for g in dict.fromkeys(f["load"] for f in FILES.values())}
    info = {f"{k} {name}": [u for u in us if u[0] == k] for name, us in sets.items() for k in INPUTS}
    print("\ngroup (units): t100 / base at 1, 2, 5% (lowest unit) || base seed s+1 / seed s")
    failed = []
    for name, us in (sets | info).items():
        v = {x: [ratio(u, x) for u in us] for x in LEVELS}
        print(f"  {name:20} ({len(us):2}) " + "  ".join(f"{st.median(v[x]):.3f} ({min(v[x]):.3f})" for x in LEVELS) + " || " + "  ".join(f"{st.median(again(u, x) for u in us):.3f}" for x in LEVELS))
        if name in sets:
            failed += [f"{name} at {x:.0%}: {st.median(v[x]):.3f}" for x in (0.02, 0.05) if st.median(v[x]) < (0.98 if name == "ALL" else 0.95)]
    print("\nHARM CHECK:", "PASS" if not failed else "FAIL, " + "; ".join(failed))


if __name__ == "__main__":
    stage, *arg = sys.argv[1:]
    {"tables": tables, "submit": submit, "run": run, "evaluate": evaluate}[stage](*arg)
