#!/usr/bin/env python3
"""PXD030780: run the frozen pipeline (confirmation.md in this folder) in resumable stages.

  confirm_run.py freeze            record the hashes of raw files, programs and settings
  confirm_run.py submit [JOB ..]   check those hashes, queue every stage behind the given jobs
  confirm_run.py convert N | extract N | align | search SEED METHOD      one stage

Everything except the input files and the group design is as for PXD028735
(tools/matrix_diagnosis/confirm_run.py). Writes only under experiments/pxd030780."""
import hashlib
import json
import os

import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
sys.dont_write_bytecode = True
sys.path.insert(0, str(REPO / "tools/matrix_diagnosis"))
import check_mzml  # noqa: E402

OUT = REPO / "experiments/pxd030780"
ARCHIVE = Path.home() / "Data/uno_lfq_paper_20260916/development"
UNO = REPO / "experiments/confirm/uno"
FASTA, RT = Path.home() / "Data/PXD028735/reference/three_species.fasta", ARCHIVE / "ionstar/rt.urtc"
IMAGE = "proteowizard/pwiz-skyline-i-agree-to-the-vendor-licenses@sha256:52d830174eec595fc9fb17628effbbacec8b931fc13620a87fb44c77263daaef"
NAMES = [f"TechAE_{g}{i:02d}" for g in "ABCDE" for i in range(1, 6)]
CHUNKS, FREE_GB = 5, 60


def sha(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def frozen_files():
    tools = [HERE, HERE.with_name("confirm_judge.py"), HERE.with_name("moderated_tests.py"), REPO / "tools/matrix_diagnosis/check_mzml.py",
             HERE.with_name("design_PXD030780.json"),
             *(Path.home() / "Repos/uno-lfq-paper/benchmark" / f"quantitative_{n}.py" for n in ("metrics", "mapping"))]
    return [UNO, ARCHIVE / "bin/koth_ff", ARCHIVE / "bin/koth_align", FASTA, RT, *tools,
            *(ARCHIVE / "config" / f"{n}.toml" for n in ("detection", "alignment", "search"))]


def freeze():
    raw = [OUT / "raw" / f"{n}.raw" for n in NAMES]
    record = {str(p): sha(p) for p in [*frozen_files(), *raw]} | {"image": IMAGE}
    with open(OUT / "frozen.json", "x") as fh:  # never overwritten
        fh.write(json.dumps(record, indent=1) + "\n")
    print(len(record), "entries frozen")


def disk():
    free = shutil.disk_usage(OUT).free / 1024**3
    if free < FREE_GB:
        sys.exit(f"only {free:.0f} GB free, {FREE_GB} must stay: stopped")


def run(name, cmd, done, ratio=None):
    if done.exists():
        return
    env = {k: v for k, v in os.environ.items() if not k.startswith("UNO_")}
    env.update(RAYON_NUM_THREADS=os.environ.get("AJS_CPU", "4"), LD_LIBRARY_PATH=str(ARCHIVE / "lib"),
               UNO_RT_CACHE="0", UNO_IM_CACHE="0")
    with open(OUT / "logs" / f"{name}.log", "w") as log:
        code = subprocess.run(["/usr/bin/time", "-v", *map(str, cmd)], env=env, stdout=log, stderr=log).returncode
    if code:
        sys.exit(f"{name} failed with exit code {code}")
    shown = "ratio abundance: log2 run offsets removed" in (OUT / "logs" / f"{name}.log").read_text()
    if ratio is not None and shown != ratio:
        sys.exit(f"{name}: ratio abundance active is {shown}, expected {ratio}")
    done.write_text("ok\n")


def convert(name):
    """raw to centroid mzML as for PXD028735, then the damage check. MS2 findings are only
    reported: the pipeline reads MS1, and ion-trap MS2 spectra can be empty."""
    disk()
    final, report = OUT / "mzml" / f"{name}.mzML", OUT / "logs" / f"{name}.check"
    part = OUT / "mzml" / f"{name}.part"
    if not final.exists():
        part.mkdir(exist_ok=True)
        mounts = ["-v", f"{OUT / 'raw'}:/input:ro", "-v", f"{part}:/output"]
        base = ["docker", "run", "--rm", "--network", "none", "-e", "WINEDEBUG=-all", *mounts, IMAGE]
        with open(OUT / "logs" / f"convert_{name}.log", "w") as log:
            code = subprocess.run([*base, "wine", "msconvert", f"/input/{name}.raw", "--mzML", "--zlib", "--filter",
                                   "peakPicking true 1-", "-o", "/output"], stdout=log, stderr=log).returncode
            code |= subprocess.run([*base, "chown", "-R", f"{os.getuid()}:{os.getgid()}", "/output"], stdout=log, stderr=log).returncode
        if code or not (part / final.name).exists():
            sys.exit(f"conversion of {name} failed with exit code {code}")
        (part / final.name).rename(final)
        part.rmdir()
    if not report.exists():
        n, bad = check_mzml.damage(final)
        ms1 = [b for b in bad if " MS2: " not in b]
        text = f"{name}: {n} spectra, {len(ms1)} damaged MS1 or file problems, {len(bad) - len(ms1)} MS2 findings\n" + "\n".join([*ms1, *bad][:200])
        print(text.splitlines()[0], *ms1[:10], sep="\n  ", flush=True)
        if ms1 or not n:
            (OUT / "logs" / f"{name}.DAMAGED").write_text(text + "\n")
            sys.exit(f"DAMAGED INPUT {name}: nothing extracted from it; tell the lead")
        report.write_text(text + "\n")


def verify():
    """Stop unless every frozen file is recorded and unchanged."""
    record = json.loads((OUT / "frozen.json").read_text())
    expected = {str(p) for p in frozen_files()} | {str(OUT / "raw" / f"{n}.raw") for n in NAMES} | {"image"}
    if set(record) != expected or record["image"] != IMAGE:
        sys.exit(f"the frozen record does not list the expected files: {sorted(set(record) ^ expected)}")
    changed = [p for p, h in record.items() if p != "image" and sha(p) != h]
    if changed:
        sys.exit(f"changed since the freeze: {changed}")
    print(len(record), "frozen entries unchanged", file=sys.stderr)


def submit(after):
    verify()

    def ajs(title, est, limit, cpu, mem, stage, before=(), queue=()):
        cmd = ["ajs", "submit", "--json", "-c", str(cpu), "-m", mem, "-t", limit, "-p", "uno", "--meta", f"est={est}",
               "-T", f"uno PXD030780: {title}", "-d", "One-time confirmation of the moderated t with treat on unseen data"]
        for j in before:
            cmd += ["--after-ok", str(j)]
        for j in queue:
            cmd += ["--after-any", str(j)]
        out = subprocess.run([*cmd, "--", sys.executable, str(HERE), *stage], capture_output=True, text=True, check=True)
        return json.loads(out.stdout)["id"]
    c = [ajs(f"convert {i + 1}/{CHUNKS}", "15m", "45m", 2, "4G", ["convert", str(i)], queue=after) for i in range(CHUNKS)]
    x = [ajs(f"features {i + 1}/{CHUNKS}", "8m", "30m", 8, "4G", ["extract", str(i)], c) for i in range(CHUNKS)]
    align = ajs("alignment", "40m", "90m", 8, "12G", ["align"], x)
    print(*c, *x, align, *(ajs(f"search seed {s} {m}", "5m", "30m", 8, "6G", ["search", str(s), m], [align]) for s in (0, 1, 2) for m in ("sum", "ratio")))


def main(stage, *arg):
    done = OUT / "done"
    for d in ("logs", "done", "mzml"):
        (OUT / d).mkdir(exist_ok=True)
    if stage == "freeze":
        freeze()
    elif stage == "submit":
        submit(arg)
    elif stage == "convert":
        for n in NAMES[int(arg[0])::CHUNKS]:
            convert(n)
    elif stage == "extract":
        assert all((OUT / "logs" / f"{n}.check").exists() for n in NAMES), "every file must pass the damage check first"
        for n in NAMES[int(arg[0])::CHUNKS]:
            disk()
            run(f"extract_{n}", [ARCHIVE / "bin/koth_ff", OUT / "mzml" / f"{n}.mzML", "--config", ARCHIVE / "config/detection.toml",
                "--output", OUT / "features", "--threads", "8"], done / f"extract_{n}")
    elif stage == "align":
        disk()
        assert sorted(p.name for p in (OUT / "features").iterdir()) == NAMES
        run("align", [ARCHIVE / "bin/koth_align", OUT / "features", "--config", ARCHIVE / "config/alignment.toml",
            "--output", OUT / "aligned"], done / "align")
    elif stage == "search":
        seed, method = arg
        d = OUT / f"seed{seed}" / method
        d.mkdir(parents=True, exist_ok=True)
        run(f"search_{seed}_{method}", [UNO, "--config", ARCHIVE / "config/search.toml", "--fasta", FASTA, "--rt-model", RT,
            "--seed", seed, "--matrix-long", OUT / "aligned", "--matrix-min-runs", "2", "--out-proteins", d / "proteins.tsv",
            "--out-lfq", d / "lfq.tsv", "--out-abundance", d / "abundance.tsv", "--abundance-method", method],
            done / f"search_{seed}_{method}", ratio=method == "ratio")


if __name__ == "__main__":
    main(*sys.argv[1:])
