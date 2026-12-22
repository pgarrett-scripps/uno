#!/usr/bin/env python3
"""Paired depth scoreboard for uno: one variant (binary + config + env) against a baseline.

  scoreboard.py submit NAME --binary B [--config C] [--env K=V] [--arms ..] [--seeds ..] [--groups ..]
  scoreboard.py report NAME [--baseline base] [--identical]
  scoreboard.py null [--baseline base]

`submit` freezes the binary and config under $UNO_SCOREBOARD_DIR/runs/NAME, then queues
one ajs job per arm, seed and block of six files. Finished searches are skipped, so
resubmitting resumes. Outputs are ARM.DATASET.SEED.{tsv,log,time}.

Inputs live in $UNO_SCOREBOARD_DIR/inputs.json (default experiments/scoreboard, untracked):
  {"fasta": .., "rt_model": .., "config": .., "n_human": .., "n_yeast": ..,
   "files": [{"dataset": .., "group": .., "biosaur2": <features.tsv>, "raw": <mzML>}, ..]}

Depth is the largest number of human proteins at an entrapment ratio (yeast scaled by
database size, over human) at or below the threshold, entrapment first within score ties.
It compares variants; it is not an FDR estimate.

Accept rule (fixed 2026-12-22, before any result). The unit is one file in one arm,
summarised by its median over seeds. Accept only if all hold:
  1. median ratio to baseline > 1 for depth at 1%, and at 5%;
  2. no unit has a ratio below 0.95 at 5%;
  3. pooled yeast/human on uno's own q <= 1% lists is no higher than baseline.
"""
import argparse
import csv
import hashlib
import json
import os
import shutil
import statistics as st
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = Path(os.environ.get("UNO_SCOREBOARD_DIR", REPO / "experiments/scoreboard"))
RUNS = WORK / "runs"
ARMS, BLOCK = ("biosaur2", "raw"), 6


def inputs():
    return json.loads((WORK / "inputs.json").read_text())


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------- run
def submit(a):
    inp, run = inputs(), RUNS / a.name
    spec = {"binary_sha256": sha256(a.binary), "config_sha256": sha256(a.config or inp["config"]),
            "env": dict(e.split("=", 1) for e in a.env)}
    spec_path = run / "spec.json"
    if spec_path.exists():
        if json.loads(spec_path.read_text()) != spec:
            sys.exit(f"{a.name} already exists with a different binary, config or env; use a new name")
    else:
        run.mkdir(parents=True)
        shutil.copy2(a.binary, run / "uno")
        shutil.copy2(a.config or inp["config"], run / "config.toml")
        spec_path.write_text(json.dumps(spec, indent=1))
    files = [f for f in inp["files"] if not a.groups or f["group"] in a.groups]
    for arm in a.arms:
        for seed in a.seeds:
            for i in range(0, len(files), BLOCK):
                block = [f["dataset"] for f in files[i:i + BLOCK]]
                if all((run / f"{arm}.{d}.{seed}.tsv").exists() for d in block):
                    continue
                cmd = ["ajs", "submit", "--json", "-c", "8", "-m", "4G", "-t", "30m", "-p", "uno",
                       "--meta", "est=9m", "-T", f"uno {a.name} {arm} s{seed} b{i // BLOCK}",
                       "-d", a.why or f"uno scoreboard, variant {a.name}"]
                for j in a.after_ok:
                    cmd += ["--after-ok", str(j)]
                cmd += ["-e", f"UNO_SCOREBOARD_DIR={WORK}", "--", sys.executable,
                        str(Path(__file__).resolve()), "chunk", a.name, arm, str(seed), *block]
                out = subprocess.run(cmd, capture_output=True, text=True)
                if out.returncode:
                    sys.exit(out.stdout + out.stderr)
                print(json.loads(out.stdout)["id"], a.name, arm, seed, i // BLOCK)


def chunk(a):
    inp, run = inputs(), RUNS / a.name
    paths = {f["dataset"]: f for f in inp["files"]}
    # Inherited UNO_* settings would silently change the variant.
    env = {k: v for k, v in os.environ.items() if not k.startswith("UNO_")}
    env.update(RAYON_NUM_THREADS="8", OMP_NUM_THREADS="8", OPENBLAS_NUM_THREADS="1",
               UNO_RT_CACHE="0", UNO_IM_CACHE="0")
    env.update(json.loads((run / "spec.json").read_text())["env"])
    failed = 0
    for d in a.datasets:
        out = run / f"{a.arm}.{d}.{a.seed}"
        tsv = Path(f"{out}.tsv")
        if tsv.exists():
            continue
        flag = {"biosaur2": "--features", "raw": "--raw"}[a.arm]
        cmd = ["/usr/bin/time", "-f", "%e %U %S %M", "-o", f"{out}.time", str(run / "uno"),
               flag, paths[d][a.arm], "--fasta", inp["fasta"], "--config", str(run / "config.toml"),
               "--rt-model", inp["rt_model"], "--seed", str(a.seed), "--out-proteins", f"{out}.part"]
        with open(f"{out}.log", "w") as log:
            rc = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        if rc:
            failed += 1
        else:
            os.replace(f"{out}.part", tsv)
        print("FAIL" if rc else "ok", out.name, flush=True)
    sys.exit(bool(failed))


# ---------------------------------------------------------------- score
def score(path, scale):
    """(depth at 1%, depth at 5%, human and yeast at reported q <= 1%)."""
    rows, human1, yeast1 = [], 0, 0
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["decoy"] not in ("0", "False", "false"):
                continue
            y, h = "_YEAST" in r["accession"], "_HUMAN" in r["accession"]
            if y == h:
                continue
            rows.append((-float(r["binomial_score"]), h))  # yeast first within a tie
            if float(r["q_value"]) <= 0.01:
                human1 += h
                yeast1 += y
    rows.sort()
    human = yeast = d1 = d5 = 0
    for _, h in rows:
        human += h
        yeast += not h
        if human:
            ratio = yeast * scale / human
            if ratio <= 0.01:
                d1 = human
            if ratio <= 0.05:
                d5 = human
    return d1, d5, human1, yeast1


def load(name, inp):
    scale, cache_path = inp["n_human"] / inp["n_yeast"], RUNS / name / "scores.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    out = {}
    for p in sorted((RUNS / name).glob("*.tsv")):
        arm, dataset, seed = p.stem.split(".")
        mt = p.stat().st_mtime_ns
        if cache.get(p.name, [None])[0] != mt:
            cache[p.name] = [mt, sha256(p), *score(p, scale)]
        t = p.with_suffix(".time")
        cpu, mem = (float(x) for x in t.read_text().split()[-3::2]) if t.exists() else (None, None)
        _, sha, d1, d5, h, y = cache[p.name]
        out[arm, dataset, int(seed)] = dict(sha=sha, d1=d1, d5=d5, h=h, y=y, cpu=cpu, mem=mem)
    cache_path.write_text(json.dumps(cache))
    return out


def verdict(new, base, seeds_new, seeds_base, units):
    """Accept-rule quantities for {unit: median} built from the given seeds."""
    med = lambda D, u, k, ss: st.median(D[(*u, s)][k] for s in ss)  # noqa: E731
    ratio = {k: {u: med(new, u, k, seeds_new) / max(1, med(base, u, k, seeds_base)) for u in units}
             for k in ("d1", "d5")}
    pool = lambda D, ss: (sum(D[(*u, s)]["h"] for u in units for s in ss),  # noqa: E731
                          sum(D[(*u, s)]["y"] for u in units for s in ss))
    (hn, yn), (hb, yb) = pool(new, seeds_new), pool(base, seeds_base)
    checks = {"median ratio at 1% > 1": st.median(ratio["d1"].values()) > 1,
              "median ratio at 5% > 1": st.median(ratio["d5"].values()) > 1,
              "no unit below 0.95 at 5%": min(ratio["d5"].values()) >= 0.95,
              "own-1% yeast/human no higher": yn / max(1, hn) <= yb / max(1, hb)}
    return ratio, (hb, yb, hn, yn), checks


def report(a):
    inp = inputs()
    base, new = load(a.baseline, inp), load(a.name, inp)
    keys = sorted(new.keys() & base.keys())
    if not keys:
        sys.exit("no searches in common")
    same = sum(new[k]["sha"] == base[k]["sha"] for k in keys)
    print(f"{a.name} vs {a.baseline}: {len(keys)} paired searches, {same} byte-identical")
    if a.identical:
        for k in keys:
            if new[k]["sha"] != base[k]["sha"]:
                print("differs:", *k)
        sys.exit(same != len(keys))
    seeds = sorted({k[2] for k in keys})
    units = [u for u in sorted({k[:2] for k in keys}) if all((*u, s) in keys for s in seeds)]
    partial = {k[:2] for k in keys} - set(units)
    if partial:
        print(f"skipped, incomplete seeds: {sorted(partial)}")
    group = {f["dataset"]: f["group"] for f in inp["files"]}
    print("arm\tdataset\t1% base>new (ratio)\t5% base>new (ratio)\town-1% human\town-1% yeast\t5% seed range base>new")
    for u in units:
        v = lambda D, k: [D[(*u, s)][k] for s in seeds]  # noqa: E731
        c = [*u]
        for k in ("d1", "d5"):
            b, n = st.median(v(base, k)), st.median(v(new, k))
            c.append(f"{b:.0f}>{n:.0f} ({n / max(1, b):.3f})")
        c += [f"{sum(v(base, k))}>{sum(v(new, k))}" for k in ("h", "y")]
        c.append(">".join(str(max(v(D, "d5")) - min(v(D, "d5"))) for D in (base, new)))
        print(*c, sep="\t")
    sets = {f"{arm}/{g}": [u for u in units if u[0] == arm and group[u[1]] == g]
            for arm in ARMS for g in dict.fromkeys(group.values())}
    sets["ALL"] = units
    for name, us in sets.items():
        if not us:
            continue
        ratio, (hb, yb, hn, yn), checks = verdict(new, base, seeds, seeds, us)
        line = [f"{name} ({len(us)} units)"]
        for k, t in (("d1", "1%"), ("d5", "5%")):
            r = list(ratio[k].values())
            line.append(f"{t} x{st.median(r):.3f}, up {sum(x > 1 for x in r)} down {sum(x < 1 for x in r)}, min {min(r):.3f}")
        line.append(f"own-1% human {hb}>{hn} yeast {yb}>{yn} ratio {yb / max(1, hb):.5f}>{yn / max(1, hn):.5f}")
        for k, t in (("cpu", "user CPU"), ("mem", "peak mem")):
            r = [new[(*u, s)][k] / base[(*u, s)][k] for u in us for s in seeds
                 if new[(*u, s)][k] and base[(*u, s)][k]]
            if r:
                line.append(f"{t} x{st.median(r):.2f}")
        print(" | ".join(line))
    for c, ok in checks.items():
        print("pass" if ok else "FAIL", c)
    print("ACCEPT" if all(checks.values()) else "REJECT",
          "" if len(units) == 2 * len(group) else f"(partial: {len(units)} of {2 * len(group)} units)")


def null(a):
    """How often would the rule reject or accept a variant identical to the baseline?

    Splits the baseline's own seeds into disjoint triples, on units with >= 6 seeds."""
    from itertools import combinations
    base = load(a.baseline, inputs())
    by = {}
    for arm, d, s in base:
        by.setdefault((arm, d), set()).add(s)
    units = [u for u, s in by.items() if len(s) >= 6]
    seeds = sorted(set.intersection(*(by[u] for u in units)))
    splits = [(x, y) for x in combinations(seeds, 3) for y in combinations(seeds, 3) if not set(x) & set(y)]
    tally, drops = {}, 0
    for x, y in splits:
        ratio, _, checks = verdict(base, base, x, y, units)
        checks["ALL FOUR"] = all(checks.values())
        for c, ok in checks.items():
            tally[c] = tally.get(c, 0) + ok
        drops += sum(r < 0.95 for r in ratio["d5"].values())
    print(f"{len(units)} units, {len(splits)} disjoint seed-triple splits of the baseline against itself")
    for c, n in tally.items():
        print(f"passes {n / len(splits):.1%}  {c}")
    print(f"chance one unit falls below 0.95 at 5%: {drops / len(splits) / len(units):.1%}")


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
sub = p.add_subparsers(required=True)
q = sub.add_parser("submit")
q.add_argument("name")
q.add_argument("--binary", required=True)
q.add_argument("--config")
q.add_argument("--env", action="append", default=[], metavar="K=V")
q.add_argument("--arms", nargs="+", choices=ARMS, default=list(ARMS))
q.add_argument("--seeds", nargs="+", type=int, default=[0, 1, 2])
q.add_argument("--groups", nargs="+")
q.add_argument("--after-ok", nargs="+", type=int, default=[])
q.add_argument("--why")
q.set_defaults(f=submit)
q = sub.add_parser("chunk")
q.add_argument("name")
q.add_argument("arm", choices=ARMS)
q.add_argument("seed", type=int)
q.add_argument("datasets", nargs="+")
q.set_defaults(f=chunk)
q = sub.add_parser("report")
q.add_argument("name")
q.add_argument("--baseline", default="base")
q.add_argument("--identical", action="store_true", help="exit nonzero unless every output is byte-identical")
q.set_defaults(f=report)
q = sub.add_parser("null")
q.add_argument("--baseline", default="base")
q.set_defaults(f=null)
if __name__ == "__main__":
    args = p.parse_args()
    args.f(args)
