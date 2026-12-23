#!/usr/bin/env python3
"""PSM-anchor benchmark on IonStar single runs: MS/MS searches, anchor tables, uno arms.

  run.py freeze                    record the hashes of binaries, settings and inputs
  run.py submit                    check those hashes, then queue everything through ajs
  run.py msms RUN ..               Sage on each run alone, then its anchor tables
  run.py uno ARM:SEED:RUN ..       uno searches (arms: base anchors block shuffled next)

Plan: agent-teams projects/uno/notes/2026-12-22-psm-anchors-benchmark.md. Writes only
under experiments/psm_anchors. Finished steps are skipped."""
import csv
import hashlib
import json
import os
import random
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "experiments/psm_anchors"
STUDY = Path.home() / "Data/uno_lfq_paper_20260916/development"
MZML = Path.home() / "Data/PXD003881/mzml"
FASTA, RT, CONFIG = STUDY / "ionstar/database.fasta", STUDY / "ionstar/rt.urtc", STUDY / "config/search.toml"
RUNS = sorted(p.name for p in (STUDY / "ionstar/features").iterdir())
SHUFFLED = (RUNS[0], RUNS[-1])
SAGE = Path("/usr/local/bin/sage")
SETTINGS = Path(__file__).with_name("sage.json")
BINARY = {a: OUT / ("uno_next" if a == "next" else "uno_psm") for a in ("base", "anchors", "block", "shuffled", "next")}


def sha(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def check_active(arm, text):
    """Exit unless uno's log shows this arm's options took effect, and no others."""
    shown = ("PSM-anchor RT calibration:" in text, "PSM locks: removed" in text)
    want = {"base": (False, False), "next": (False, False), "block": (True, True)}.get(arm, (True, False))
    if shown != want:
        sys.exit(f"{arm}: log shows (anchors, locks) = {shown}, expected {want}")


def execute(cmd, log):
    env = {k: v for k, v in os.environ.items() if not k.startswith("UNO_")}
    threads = os.environ.get("AJS_CPU", "4")
    env.update(RAYON_NUM_THREADS=threads, UNO_RT_CACHE="0", UNO_IM_CACHE="0", LD_LIBRARY_PATH=str(STUDY / "lib"))
    with open(log, "w") as fh:
        code = subprocess.run(["/usr/bin/time", "-v", *map(str, cmd)], env=env, stdout=fh, stderr=fh).returncode
    if code:
        sys.exit(f"exit code {code}: {log}")


def msms(run):
    d = OUT / "msms" / run
    if (d / "anchors.tsv").exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    execute([SAGE, SETTINGS, "-f", FASTA, "-o", d, MZML / f"{run}.gz"], d / "log.txt")
    with open(d / "results.sage.tsv") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["label"] == "1" and r["rank"] == "1"
                and float(r["spectrum_q"]) <= 0.01]
    rows.sort(key=lambda r: (r["peptide"], r["charge"], float(r["rt"])))
    rts = [r["rt"] for r in rows]
    random.Random(0).shuffle(rts)
    for name, rt in (("shuffled", rts), ("anchors", [r["rt"] for r in rows])):
        with open(d / f"{name}.part", "w") as w:
            w.write("peptide\tcharge\trt\tproteins\n")
            w.writelines(f"{r['peptide']}\t{r['charge']}\t{t}\t{r['proteins']}\n" for r, t in zip(rows, rt))
        (d / f"{name}.part").rename(d / f"{name}.tsv")


def uno(arm, seed, run):
    d = OUT / "uno" / arm
    d.mkdir(parents=True, exist_ok=True)
    out = d / f"{run}.{seed}.tsv"
    if out.exists():
        return
    cmd = [BINARY[arm], "--features", STUDY / "ionstar/features" / run / "features.tsv", "--fasta", FASTA, "--config",
           CONFIG, "--rt-model", RT, "--seed", seed, "--out-proteins", f"{out}.part"]
    if arm in ("anchors", "block", "shuffled"):
        cmd += ["--psm-anchors", OUT / "msms" / run / ("shuffled.tsv" if arm == "shuffled" else "anchors.tsv")]
    if arm == "block":
        cmd += ["--psm-locks", "block"]
    execute(cmd, f"{out}.log")
    check_active(arm, Path(f"{out}.log").read_text())
    Path(f"{out}.part").rename(out)


def hashes():
    judge = Path(__file__).with_name("judge.py")
    return {str(p): sha(p) for p in (BINARY["base"], BINARY["next"], SAGE, SETTINGS, judge, FASTA, RT, CONFIG)}


def freeze():
    if (OUT / "frozen.json").exists():
        sys.exit("already frozen")
    (OUT / "frozen.json").write_text(json.dumps(hashes(), indent=1) + "\n")


def submit():
    assert len(RUNS) == 20 and all((MZML / f"{r}.gz").exists() for r in RUNS)
    if json.loads((OUT / "frozen.json").read_text()) != hashes():
        sys.exit("a frozen file changed")

    def ajs(title, cpu, mem, est, args, after=()):
        cmd = ["ajs", "submit", "--json", "-c", str(cpu), "-m", mem, "-t", "30m", "-p", "uno", "--meta", f"est={est}",
               "-T", f"uno psm-anchors: {title}", "-d", "Does calibrating RT on a run's own MS/MS identifications add depth?"]
        for j in after:
            cmd += ["--after-ok", str(j)]
        out = subprocess.run([*cmd, "--", sys.executable, str(Path(__file__).resolve()), *args],
                             capture_output=True, text=True, check=True)
        return json.loads(out.stdout)["id"]
    todo = any(not (OUT / "msms" / r / "anchors.tsv").exists() for r in RUNS)
    ms = [] if not todo else [ajs(f"MS/MS {i + 1}/5", 8, "8G", "10m", ["msms", *RUNS[i::5]]) for i in range(5)]
    work = [f"{arm}:{s}:{r}" for s in (0, 1, 2) for r in RUNS for arm in ("base", "anchors")]
    work += [f"block:0:{r}" for r in RUNS] + [f"shuffled:{s}:{r}" for s in (0, 1, 2) for r in SHUFFLED]
    work += [f"next:0:{r}" for r in SHUFFLED]
    work = [w for w in work if not (OUT / "uno" / w.split(":")[0] / "{2}.{1}.tsv".format(*w.split(":"))).exists()]
    # The first job proves the setup; if it fails, the others stay held.
    ids = []
    for i in range(0, len(work), 4):
        ids.append(ajs(f"searches {i // 4 + 1}", 4, "4G", "21m", ["uno", *work[i:i + 4]], ids[:1] or ms))
    print(len(work), "uno searches in", len(ids), "jobs;", *ms, *ids)


if __name__ == "__main__":
    stage, *args = sys.argv[1:]
    if stage in ("freeze", "submit"):
        {"freeze": freeze, "submit": submit}[stage]()
    for a in args:
        msms(a) if stage == "msms" else uno(*a.split(":"))
