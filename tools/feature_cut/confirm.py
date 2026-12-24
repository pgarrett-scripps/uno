#!/usr/bin/env python3
"""confirm.py recount | freeze | submit | run ARM RUN SEED | judge   (confirm.md)"""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE, E = Path(__file__).resolve().parent, Path.home() / "Repos/uno-next/experiments"
OUT, INS, SEEDS = E / "feature_cut/pxd030780", E / "instruments", (0, 1, 2)
RUNS = [f"TechAE_{g}0{i}" for g in "ABCDE" for i in range(1, 6)]
sys.path[:0] = [str(HERE), str(HERE.parent / "instruments")]


def sha(p):
    with open(p, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def entries():
    ins = HERE.parent / "instruments"
    return [INS / "uno", INS / "koth_ff", INS / "entrapment.fasta", ins / "profiles/bundled.toml", ins / "report.py", ins / "make_fasta.py", HERE.parents[1] / "crates/uno/src/koth_default.toml",
            HERE / "cut.py", HERE / "evaluate.py", HERE / "confirm.py", HERE / "confirm.md", *(OUT / f"koth/{r}/features.tsv" for r in RUNS)]


def recount():
    """r from the FASTA that is searched: distinct Arabidopsis / distinct three-species peptides, I = L"""
    from make_fasta import digest, fold, read, used
    kinds = {True: set(), False: set()}
    for head, seq in read(INS / "entrapment.fasta"):
        kinds["_ARATH" in head.split()[0]] |= {fold(p) for p in digest(seq) if used(p)}
    a, t = kinds[True], kinds[False]
    print(f"Arabidopsis {len(a)}, three species {len(t)}, shared {len(a & t)}, r = {len(a) / len(t):.4f}")


def freeze():
    with open(OUT / "frozen.json", "x") as fh:
        json.dump({str(p): sha(p) for p in entries()}, fh, indent=1)
    print(len(entries()), "entries", sha(OUT / "frozen.json"))


def verify():
    rec = json.loads((OUT / "frozen.json").read_text())
    if set(rec) != {str(p) for p in entries()} or (bad := [p for p, h in rec.items() if sha(p) != h]):
        sys.exit(f"changed since the freeze: {bad if set(rec) == {str(p) for p in entries()} else 'the list of entries'}")


def run(arm, name, seed):
    base = OUT / f"search/{arm}/seed{seed}/{name}"
    base.parent.mkdir(parents=True, exist_ok=True)
    if Path(f"{base}.ok").exists():
        return
    subprocess.run(["uv", "run", "-q", "--no-project", "--with", "polars", "python", HERE / "cut.py", arm, OUT / f"koth/{name}/features.tsv", f"{base}.features.tsv"], check=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith("UNO_")} | dict(UNO_RT_CACHE="0", UNO_IM_CACHE="0", RAYON_NUM_THREADS="8")
    cmd = [INS / "uno", "--features", f"{base}.features.tsv", "--config", HERE.parent / "instruments/profiles/bundled.toml", "--fasta", INS / "entrapment.fasta",
           "--seed", seed, "--out-proteins", f"{base}.proteins.tsv", "--out-lfq", f"{base}.lfq.tsv"]
    with open(f"{base}.log", "w") as log:
        subprocess.run(["/usr/bin/time", "-f", "%e s, %M kB", "-o", f"{base}.time", *map(str, cmd)], env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    Path(f"{base}.ok").touch()


def submit():
    verify()
    jobs = OUT / "jobs"
    if jobs.exists():
        sys.exit("already submitted")
    ids = []
    for seed in SEEDS:
        for name in RUNS:
            for arm, mem in (("base", "7G"), ("t100", "4.5G")):
                a = ["ajs", "submit", "--json", "--class", "background", "-c", "8", "-m", mem, "-t", "45m", "-p", "uno", "--meta", "est=6m", "-T", f"uno feature cut, confirmation: {arm} {name} seed {seed}",
                     "-d", "One-time confirmation of the 100k feature cut on PXD030780", "--", sys.executable, HERE / "confirm.py", "run", arm, name, seed]
                ids.append(json.loads(subprocess.run(list(map(str, a)), capture_output=True, text=True, check=True).stdout)["id"])
                jobs.write_text(" ".join(map(str, ids)) + "\n")
    print(len(ids), "jobs", ids[0], "to", ids[-1])


def judge():
    import evaluate as V
    import numpy as np
    import report as R
    verify()
    med = lambda v: float(np.median(v))  # noqa: E731
    d = {(a, s, r): V.load(OUT / f"search/{a}/seed{s}/{r}") for a in ("base", "t100") for s in SEEDS for r in RUNS}
    rng = np.random.default_rng(1)
    draws = np.concatenate([5 * g + rng.integers(0, 5, (10000, 5)) for g in range(5)], axis=1)

    def ratios(get):
        return np.array([med([get(d["t100", s, r]) / get(d["base", s, r]) if get(d["base", s, r]) else np.nan for s in SEEDS]) for r in RUNS])

    def interval(v):
        return np.quantile(np.median(v[draws], axis=1), [0.025, 0.975])
    print("run: own-1% groups/ARATH base > t100 per seed; depth at 5% base > t100 per seed")
    for r in RUNS:
        print(f"  {r} " + "  ".join(f"{d['base', s, r]['n']}/{d['base', s, r]['arath']}>{d['t100', s, r]['n']}/{d['t100', s, r]['arath']}" for s in SEEDS) +
              "  | " + "  ".join(f"{d['base', s, r]['depth']}>{d['t100', s, r]['depth']}" for s in SEEDS))
    own, five = ratios(lambda x: x["n"]), ratios(lambda x: x["depth"])
    print("\nt100 / base over 25 runs: median (95% interval), lowest run; medians of groups A-E")
    rows = {"own 1%": own, **{f"depth {x:.1%}": ratios(lambda y, x=x: y["at"][x][0]) for x in V.LEVELS}}
    for k, v in rows.items():
        lo, hi = interval(v)
        print(f"  {k:12} {med(v):.3f} ({lo:.3f}-{hi:.3f}), lowest {v.min():.3f}; " + " ".join(f"{med(v[5 * g:5 * g + 5]):.3f}" for g in range(5)))
    est = {a: [R.estimate([k for r in RUNS for k, _, _ in d[a, s, r]["own"]]) for s in SEEDS] for a in ("base", "t100")}
    for a, e in est.items():
        print(f"  pooled own-1% estimate {a}: " + "  ".join(f"{x[0]:.2%} ({x[1]:.2%}-{x[2]:.2%})" for x in e) + f"; median {med([x[0] for x in e]):.3%}")
    share = [len(V.lost(d["base", s, r], d["t100", s, r])) / d["base", s, r]["n"] for s in SEEDS for r in RUNS if d["base", s, r]["n"]]
    again = [len(V.lost(d["base", s, r], d["base", (s + 1) % 3, r])) / d["base", s, r]["n"] for s in SEEDS for r in RUNS if d["base", s, r]["n"]]
    print(f"  base groups lost {med(share):.1%}; base against its next seed {med(again):.1%}")
    e = med([x[0] for x in est["t100"]])
    marks = {f"1 own-1% median {med(own):.3f} at least 1.10": med(own) >= 1.10, f"2 its interval from {interval(own)[0]:.3f} above 1": interval(own)[0] > 1,
             f"3 depth at 5%, interval from {interval(five)[0]:.3f} above 1": interval(five)[0] > 1, f"4 estimate {e:.3%} at most 1.5%": e <= 0.015}
    print("\n" + "\n".join(f"{'pass' if ok else 'FAIL'}  {k}" for k, ok in marks.items()) + f"\nVERDICT: {'PASS' if all(marks.values()) else 'FAIL'}")


if __name__ == "__main__":
    stage, *arg = sys.argv[1:]
    {"recount": recount, "freeze": freeze, "submit": submit, "run": run, "judge": judge}[stage](*arg)
