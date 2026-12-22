#!/usr/bin/env python3
"""Paired depth scoreboard for uno: one variant (binary + config + env) against a baseline.

  scoreboard.py submit NAME --binary B [--config C] [--env K=V] [--arms ..] [--seeds ..] [--groups ..]
  scoreboard.py report NAME [--baseline base] [--identical N]
  scoreboard.py null [--baseline base]

`submit` freezes the binary and config under $UNO_SCOREBOARD_DIR/runs/NAME, then queues
one ajs job per arm, seed and block of three files. Finished searches are skipped, so
resubmitting resumes. Outputs are ARM.DATASET.SEED.{tsv,log,time}.

Inputs live in $UNO_SCOREBOARD_DIR/inputs.json (default experiments/scoreboard, untracked):
  {"fasta": .., "rt_model": .., "config": .., "n_human": .., "n_yeast": ..,
   "files": [{"dataset": .., "group": .., "load": .., "biosaur2": <features.tsv>, "raw": <mzML>}, ..]}

Depth is the largest number of human proteins at an entrapment ratio (yeast scaled by
database size, over human) at or below the threshold, entrapment first within score ties.
It compares variants; it is not an FDR estimate.

Accept rule v2 (fixed 2026-12-22, before any result). The unit is one file in one arm,
summarised by its median over seeds. Accept only if all hold:
  1. gain: median ratio to baseline > 1 for depth at 1% and at 5%, and at 5% the lower
     end of a 95% bootstrap interval > 1, resampling acquisition files, not arms or seeds;
  2. loss: no unit loses more than 5% at 5% depth AND more than 3 standard errors, using
     the baseline's seed SD of log depth pooled over files of the same "load";
  3. false hits: pooled yeast/human on uno's own q <= 1% lists no higher than baseline.
     If only this fails the verdict is REFER, with an interval, not REJECT.
Clause 2 cannot see losses under about 8% (HeLa) to 20% (1 ng), or almost any at 200 pg,
so each load is also reported on its own line. Confirm a final choice on unused seeds.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
import shutil
import statistics as st
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = Path(os.environ.get("UNO_SCOREBOARD_DIR", REPO / "experiments/scoreboard"))
RUNS = WORK / "runs"
ARMS, BLOCK = ("biosaur2", "raw"), 3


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
    files = [f for f in inp["files"] if (not a.groups or f["group"] in a.groups)
             and (not a.datasets or f["dataset"] in a.datasets)]
    for arm in a.arms:
        for seed in a.seeds:
            for i in range(0, len(files), a.per_job):
                block = [f["dataset"] for f in files[i:i + a.per_job]]
                if all((run / f"{arm}.{d}.{seed}.tsv").exists() for d in block):
                    continue
                cmd = ["ajs", "submit", "--json", "-c", "8", "-m", "4G", "-t", "30m", "-p", "uno",
                       "--meta", "est=5m", "-T", f"uno {a.name} {arm} s{seed} b{i // a.per_job}",
                       "-d", a.why or f"uno scoreboard, variant {a.name}"]
                for j in a.after_ok:
                    cmd += ["--after-ok", str(j)]
                cmd += ["-e", f"UNO_SCOREBOARD_DIR={WORK}", "--", sys.executable,
                        str(Path(__file__).resolve()), "chunk", a.name, arm, str(seed), *block]
                out = subprocess.run(cmd, capture_output=True, text=True)
                if out.returncode:
                    sys.exit(out.stdout + out.stderr)
                print(json.loads(out.stdout)["id"], a.name, arm, seed, i // a.per_job)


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


def median_sd(n):
    """SD of the median of n standard normal draws."""
    rng = random.Random(0)
    return st.pstdev(st.median(rng.gauss(0, 1) for _ in range(n)) for _ in range(20000))


def seed_sd(base, load_of):
    """Baseline seed SD of log depth at 5%, pooled within load."""
    logs, var = {}, {}
    for (arm, d, _), v in base.items():
        logs.setdefault((arm, d), []).append(math.log(max(1, v["d5"])))
    for (_, d), x in logs.items():
        if len(x) > 1:
            var.setdefault(load_of[d], []).append(st.variance(x))
    return {g: math.sqrt(st.mean(v)) for g, v in var.items()}


def verdict(new, base, seeds_new, seeds_base, units, se, boots=10000):
    """Rule v2. `se` maps dataset to the standard error of a unit's log ratio at 5%."""
    med = lambda D, u, k, ss: st.median(D[(*u, s)][k] for s in ss)  # noqa: E731
    ratio = {k: {u: med(new, u, k, seeds_new) / max(1, med(base, u, k, seeds_base)) for u in units}
             for k in ("d1", "d5")}
    files, by_file, own = sorted({d for _, d in units}), {}, {}
    for d in files:
        us = [u for u in units if u[1] == d]
        by_file[d] = [ratio["d5"][u] for u in us]
        own[d] = [sum(D[(*u, s)][k] for u in us for s in ss)
                  for D, ss in ((base, seeds_base), (new, seeds_new)) for k in ("h", "y")]
    pooled = lambda ds: [sum(own[d][i] for d in ds) for i in range(4)]  # noqa: E731
    def fold(c):
        new_rate, base_rate = c[3] / max(1, c[2]), c[1] / max(1, c[0])
        return new_rate / base_rate if base_rate else math.inf if new_rate else 1.0

    rng, gain, false = random.Random(0), [], []
    for _ in range(boots):
        ds = rng.choices(files, k=len(files))
        gain.append(st.median(r for d in ds for r in by_file[d]))
        false.append(fold(pooled(ds)))
    ci = lambda x: (sorted(x)[int(0.025 * len(x))], sorted(x)[int(0.975 * len(x))])  # noqa: E731
    gain_ci, false_ci, counts = ci(gain), ci(false), pooled(files)
    lost = [u for u, r in ratio["d5"].items() if r < 0.95 and math.log(max(r, 1e-9)) < -3 * se[u[1]]]
    checks = {"median ratio at 1% > 1": st.median(ratio["d1"].values()) > 1,
              "median ratio at 5% > 1": st.median(ratio["d5"].values()) > 1,
              "5% interval lower end > 1": gain_ci[0] > 1,
              "no unit loses >5% and >3 SE at 5%": not lost,
              "own-1% yeast/human no higher": fold(counts) <= 1}
    failed = [c for c, ok in checks.items() if not ok]
    call = "ACCEPT" if not failed else "REFER" if failed == ["own-1% yeast/human no higher"] else "REJECT"
    return dict(ratio=ratio, counts=counts, gain_ci=gain_ci, false=fold(counts), false_ci=false_ci,
                lost=lost, checks=checks, call=call)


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
        if len(keys) != a.identical:
            sys.exit(f"expected {a.identical} searches, found {len(keys)}")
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
    load_of = {f["dataset"]: f["load"] for f in inp["files"]}
    sd, k_med = seed_sd(base, load_of), median_sd(len(seeds))
    se = {d: sd[g] * k_med * math.sqrt(2) for d, g in load_of.items() if g in sd}
    sets = {f"{arm}/{g}": [u for u in units if u[0] == arm and group[u[1]] == g]
            for arm in ARMS for g in dict.fromkeys(group.values())}
    sets |= {f"load {g}": [u for u in units if load_of[u[1]] == g] for g in dict.fromkeys(load_of.values())}
    sets["ALL"] = units
    for name, us in sets.items():
        if not us:
            continue
        v = verdict(new, base, seeds, seeds, us, se)
        hb, yb, hn, yn = v["counts"]
        line = [f"{name} ({len(us)} units)"]
        for k, t in (("d1", "1%"), ("d5", "5%")):
            r = list(v["ratio"][k].values())
            line.append(f"{t} x{st.median(r):.3f}, up {sum(x > 1 for x in r)} down {sum(x < 1 for x in r)}, min {min(r):.3f}")
        line.append("5% interval {:.3f}-{:.3f}".format(*v["gain_ci"]))
        line.append(f"own-1% human {hb}>{hn} yeast {yb}>{yn}, yeast/human x{v['false']:.3f} "
                    "({:.3f}-{:.3f})".format(*v["false_ci"]))
        for k, t in (("cpu", "user CPU"), ("mem", "peak mem")):
            r = [new[(*u, s)][k] / base[(*u, s)][k] for u in us for s in seeds
                 if new[(*u, s)][k] and base[(*u, s)][k]]
            if r:
                line.append(f"{t} x{st.median(r):.2f}")
        print(" | ".join(line))
    for c, ok in v["checks"].items():
        print("pass" if ok else "FAIL", c)
    if v["lost"]:
        print("lost:", *(f"{a}/{d}" for a, d in v["lost"]))
    print(v["call"], "" if len(units) == 2 * len(group) else f"(partial: {len(units)} of {2 * len(group)} units)")


def null(a):
    """How often does the rule accept the baseline against itself?

    Random disjoint seed triples, on units with at least 6 seeds."""
    inp = inputs()
    base = load(a.baseline, inp)
    load_of = {f["dataset"]: f["load"] for f in inp["files"]}
    by = {}
    for arm, d, s in base:
        by.setdefault((arm, d), set()).add(s)
    units = [u for u, s in by.items() if len(s) >= 6]
    seeds = sorted(set.intersection(*(by[u] for u in units)))
    sd, k_med = seed_sd(base, load_of), median_sd(3)
    se = {d: sd[g] * k_med * math.sqrt(2) for d, g in load_of.items() if g in sd}
    rng, tally, n = random.Random(1), {}, 400
    for _ in range(n):
        x = rng.sample(seeds, 6)
        v = verdict(base, base, x[:3], x[3:], units, se, boots=400)
        for c, ok in [*v["checks"].items(), (v["call"], True)]:
            tally[c] = tally.get(c, 0) + ok
    print(f"{len(units)} units, {n} random disjoint seed-triple splits of the baseline against itself")
    for c, m in tally.items():
        print(f"{m / n:.1%}  {c}")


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
q.add_argument("--datasets", nargs="+")
q.add_argument("--per-job", type=int, default=BLOCK, help="files per ajs job")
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
q.add_argument("--identical", type=int, metavar="N", help="exit nonzero unless exactly N outputs exist and all are byte-identical")
q.set_defaults(f=report)
q = sub.add_parser("null")
q.add_argument("--baseline", default="base")
q.set_defaults(f=null)
if __name__ == "__main__":
    args = p.parse_args()
    args.f(args)
