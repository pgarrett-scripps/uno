#!/usr/bin/env python3
"""run.py search SET ARM NAME SEED | smoke | round | off ARM DATASET | off-all

SET C: PXD030780, A: PXD028735 development runs, B: the 18 short files (NAME = INPUT.DATASET). Each search is the finished one
(same table, FASTA, models, seed, no caches) with the new binary and `scoring.rt_curve_bend = true`. Results: experiments/rt_curve/search."""
import csv
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE, E = Path(__file__).resolve().parent, Path.home() / "Repos/uno-next/experiments"
OUT, F, SEEDS = E / "rt_curve", E / "feature_cut", (0, 1, 2)
UNO, NEXT = OUT / "uno_rtcurve", E / "max_features/uno_after"  # NEXT: the build of next 0a404ff
INP = json.loads((E / "scoreboard/inputs.json").read_text())
FILES = {f["dataset"]: f for f in INP["files"]}
UNITS = [f"{k}.{n}" for k in ("biosaur2", "koth") for n in FILES]
RUNS_C = [f"TechAE_{g}0{i}" for g in "ABCDE" for i in range(1, 6)]
RUNS_A = [f"{c}_Sample_{x}_01" for c, x in (("B", "Alpha"), ("A", "Beta"), ("B", "Beta"), ("A", "Gamma"), ("B", "Gamma"))]
SMOKE = [("C", "base", f"TechAE_{r}") for r in ("D01", "A05", "E04", "B04")] + [("C", "t100", f"TechAE_{r}") for r in ("C02", "C04")] + [("B", "base", "koth.astral_200pg_rep1")]
ROUND = [("C", a, r) for r in RUNS_C for a in ("base", "t100")] + [("A", a, r) for r in RUNS_A for a in ("base", "t100")] + [("B", "base", u) for u in UNITS]
MEM = {("C", "base"): "7G", ("A", "base"): "7.5G", ("C", "t100"): "4.5G", ("A", "t100"): "4.5G", ("B", "base"): "4G"}


def inputs(kind, arm, name, seed):
    """feature table, FASTA, config, RT model of the finished search"""
    ent, cfg = E / "instruments/entrapment.fasta", HERE.parents[1] / "tools/rt_curve/bundled.toml"
    if kind == "C":
        return F / f"pxd030780/search/{arm}/seed{seed}/{name}.features.tsv", ent, cfg, None
    if kind == "A":
        return F / f"search/{arm}/seed{seed}/LFQ_Orbitrap_DDA_Condition_{name}.features.tsv", ent, cfg, None
    return F / f"harm/tables/{arm}.{name}.tsv", INP["fasta"], INP["config"], INP["rt_model"]


def env():
    return {k: v for k, v in os.environ.items() if not k.startswith("UNO_")} | dict(UNO_RT_CACHE="0", UNO_IM_CACHE="0", RAYON_NUM_THREADS="8", OMP_NUM_THREADS="8", OPENBLAS_NUM_THREADS="1")


def search(kind, arm, name, seed):
    base = OUT / f"search/{kind}/{arm}/seed{seed}/{name}"
    base.parent.mkdir(parents=True, exist_ok=True)
    if Path(f"{base}.ok").exists():
        return print("exists")
    table, fasta, config, model = inputs(kind, arm, name, seed)
    text = Path(config).read_text()
    assert "[scoring]" not in text
    Path(f"{base}.toml").write_text(text + "\n[scoring]\nrt_curve_bend = true\n")
    cmd = [UNO, "--features", table, "--fasta", fasta, "--config", f"{base}.toml", "--seed", seed, "--out-proteins", f"{base}.proteins.tsv", *(["--rt-model", model] if model else [])]
    with open(f"{base}.log", "w") as log:
        subprocess.run(["/usr/bin/time", "-f", "%e s, %M kB", "-o", f"{base}.time", *map(str, cmd)], env=env(), stdout=log, stderr=subprocess.STDOUT, check=True)
    m = json.loads(Path(f"{base}.proteins.tsv.manifest.json").read_text())
    assert m["effective_config"]["scoring"]["rt_curve_bend"] is True
    Path(f"{base}.ok").touch()


def submit(what, title, jobs):
    file = OUT / f"jobs.{what}"
    if file.exists():
        sys.exit(f"{file} exists: already submitted")
    ids = []
    for args, mem, est in jobs:
        a = ["ajs", "submit", "--json", "--class", "background", "-c", "8", "-m", mem, "-t", "45m", "-p", "uno", "--meta", f"est={est}", "-T", f"uno RT curve, {title}: {' '.join(map(str, args[1:]))}",
             "-d", "Does a first RT curve that follows the bend stop uno searches from collapsing by seed", "--", sys.executable, HERE / "run.py", *args]
        ids.append(json.loads(subprocess.run(list(map(str, a)), capture_output=True, text=True, check=True).stdout)["id"])
        file.write_text(" ".join(map(str, ids)) + "\n")
    print(len(ids), "jobs", ids[0], "to", ids[-1])


def searches(units):
    return [(("search", *u, s), MEM[u[0], u[1]], "6m" if u[0] != "B" else "2m") for s in SEEDS for u in units]


def off(arm, name):
    """option off: every output and the manifest against the build of next, and the protein table against the archive"""
    f = FILES[name]
    route = ["--features", f["biosaur2"]] if arm == "biosaur2" else ["--raw", f["raw"]]
    outs = ("proteins", "peptides", "lfq", "abundance", "quant-evidence", "peptide-scores")
    got, table = {}, {}
    for build in (NEXT, UNO):
        with tempfile.TemporaryDirectory(dir=OUT) as t:
            cmd = [build, *route, "--fasta", INP["fasta"], "--config", INP["config"], "--rt-model", INP["rt_model"], "--seed", "0"]
            for o in outs:
                cmd += [f"--out-{o}", f"{t}/{o}"]
            r = subprocess.run(list(map(str, cmd)), env=env(), capture_output=True, text=True)
            if r.returncode:
                sys.exit(r.stderr[-1500:])
            m = json.loads(Path(t, "proteins.manifest.json").read_text().replace(t, "OUT"))
            m.pop("command")
            got[build] = {o: hashlib.sha256(Path(t, o).read_bytes()).hexdigest() for o in outs} | {"manifest": m}
            table[build] = plain(Path(t, "proteins"))
    a, b = got.values()
    res = dict(arm=arm, dataset=name, differ=[k for k in a if a[k] != b[k]], archive=table[UNO] == plain(E / f"scoreboard/runs/base/{arm}.{name}.0.tsv"))
    (OUT / "off").mkdir(exist_ok=True)
    (OUT / f"off/{arm}.{name}.json").write_text(json.dumps(res))
    print(res)
    sys.exit(bool(res["differ"]) or not res["archive"])


def plain(path):  # the archive predates the mean_rt_diff fix (188c6c1)
    with open(path) as fh:
        return [{k: v for k, v in r.items() if k != "mean_rt_diff"} for r in csv.DictReader(fh, delimiter="\t")]


if __name__ == "__main__":
    stage, *arg = sys.argv[1:]
    if stage == "search":
        search(*arg)
    elif stage == "smoke":
        submit("smoke", "smoke test", searches(SMOKE))
    elif stage == "round":
        import judge
        judge.verify()
        submit("round", "judged round", searches(ROUND))  # smoke searches already there are kept: same binary, same input
    elif stage == "off":
        off(*arg)
    elif stage == "off-all":
        submit("off", "option off", [(("off", *u.replace("koth.", "raw.").split(".", 1)), "6G", "5m") for u in UNITS])
