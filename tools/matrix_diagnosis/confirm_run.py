#!/usr/bin/env python3
"""Run the frozen confirmation (confirmation.md) in resumable stages.

  confirm_run.py submit          queue extraction, alignment and searches through ajs
  confirm_run.py check           refuse damaged mzML (extract runs it first if needed)
  confirm_run.py extract N | align | search SEED    one stage (called by the queue)

Reads the archived binaries, settings and mzML; writes only under experiments/confirm."""
import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "experiments/confirm"
ARCHIVE = Path.home() / "Data/uno_lfq_paper_20260916/development"
SET = Path.home() / "Data/PXD028735"
UNO = OUT / "uno"
MZML = sorted((SET / "mzml").glob("LFQ_Orbitrap_DDA_Condition_*.mzML"))
FASTA, RT = SET / "reference/three_species.fasta", ARCHIVE / "ionstar/rt.urtc"


def sha(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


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
    # Proof that the method took effect: only ratio abundance logs its run offsets.
    shown = "ratio abundance: log2 run offsets removed" in (OUT / "logs" / f"{name}.log").read_text()
    if ratio is not None and shown != ratio:
        sys.exit(f"{name}: ratio abundance active is {shown}, expected {ratio}")
    done.write_text("ok\n")


def check():
    """Stop if any spectrum of the 24 files is empty, unordered in m/z, unreadable or above 1e13."""
    import check_mzml
    done = OUT / "done/check"
    if done.exists():
        return
    with ProcessPoolExecutor(int(os.environ.get("AJS_CPU", "4"))) as pool:
        found = dict(zip(MZML, pool.map(check_mzml.damage, MZML)))
    for f, (n, bad) in found.items():
        print(f"{f.name}: {n} spectra, {len(bad)} damaged", *bad[:20], sep="\n  " if bad else "", flush=True)
    if len(found) != 24 or any(bad or not n for n, bad in found.values()):
        sys.exit("DAMAGED INPUT: nothing extracted; tell the lead")
    done.write_text("ok\n")


def submit():
    assert len(MZML) == 24 and UNO.exists()
    (OUT / "logs").mkdir(exist_ok=True)
    (OUT / "done").mkdir(exist_ok=True)
    files = [UNO, ARCHIVE / "bin/koth_ff", ARCHIVE / "bin/koth_align", FASTA, RT,
             *(ARCHIVE / "config" / f"{n}.toml" for n in ("detection", "alignment", "search"))]
    (OUT / "frozen.json").write_text(json.dumps({str(p): sha(p) for p in files}, indent=1) + "\n")

    def ajs(title, est, mem, stage, after=()):
        cmd = ["ajs", "submit", "--json", "-c", "8", "-m", mem, "-t", "30m", "-p", "uno", "--meta", f"est={est}",
               "-T", f"uno confirm: {title}", "-d", "One-time confirmation of ratio abundance on PXD028735"]
        for j in after:
            cmd += ["--after-ok", str(j)]
        out = subprocess.run([*cmd, "--", sys.executable, str(Path(__file__).resolve()), *stage],
                             capture_output=True, text=True, check=True)
        return json.loads(out.stdout)["id"]
    ids = [ajs(f"features {i + 1}/4", "8m", "4G", ["extract", str(i)]) for i in range(4)]
    align = ajs("alignment", "20m", "12G", ["align"], ids)
    print(*ids, align, *(ajs(f"searches, seed {s}", "12m", "6G", ["search", str(s)], [align]) for s in (0, 1, 2)))


def main(stage, *arg):
    if stage == "submit":
        return submit()
    done = OUT / "done"
    if stage == "check":
        check()
    elif stage == "extract":
        check()
        for f in MZML[int(arg[0])::4]:
            run(f"extract_{f.stem}", [ARCHIVE / "bin/koth_ff", f, "--config", ARCHIVE / "config/detection.toml",
                "--output", OUT / "features", "--threads", "8"], done / f"extract_{f.stem}")
    elif stage == "align":
        assert len(list((OUT / "features").iterdir())) == 24
        run("align", [ARCHIVE / "bin/koth_align", OUT / "features", "--config", ARCHIVE / "config/alignment.toml",
            "--output", OUT / "aligned"], done / "align")
    elif stage == "search":
        for method in ("sum", "ratio"):
            d = OUT / f"seed{arg[0]}" / method
            d.mkdir(parents=True, exist_ok=True)
            run(f"search_{arg[0]}_{method}", [UNO, "--config", ARCHIVE / "config/search.toml", "--fasta", FASTA,
                "--rt-model", RT, "--seed", arg[0], "--matrix-long", OUT / "aligned", "--matrix-min-runs", "2",
                "--out-proteins", d / "proteins.tsv", "--out-lfq", d / "lfq.tsv", "--out-abundance", d / "abundance.tsv",
                "--abundance-method", method], done / f"search_{arg[0]}_{method}", ratio=method == "ratio")


if __name__ == "__main__":
    main(*sys.argv[1:])
