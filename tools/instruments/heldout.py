#!/usr/bin/env python3
"""Held-out check of the SCIEX profile (heldout.md):
  heldout.py freeze | submit | prepare NAME | judge | rehearse     (rehearse: judge on the development files)"""
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = Path.home() / "Repos/uno-next/experiments/instruments"
SCIEX = Path.home() / "Data/public/rawbridge/sciex/PXD028735"
ORBI = Path.home() / "Data/PXD028735/mzml"
SAMPLES, SEEDS = ("Beta_01", "Beta_02", "Gamma_01"), (0, 1, 2)
ERROR, SHARE, FEWEST, FREE_GB = 0.015, 0.25, 400, 60
name = lambda kind, c, s: f"LFQ_{kind}_DDA_Condition_{c}_Sample_{s}"  # noqa: E731
NAMES = [name("TTOF6600", c, s) for s in SAMPLES for c in "AB"]


def sha(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def tools():
    scripts = ["convert.sh", "features.sh", "cut_features.py", "offset.py", "make_fasta.py", "mass_error.py", "sum_drift.py", "check_ms1.py",
               "variant.sh", "variant_offset.sh", "search.sh", "report.py", "heldout.py", "heldout.md", "variants.md", "profiles/bundled.toml"]
    return [*(HERE / s for s in scripts), HERE.parent / "matrix_diagnosis/check_mzml.py", HERE.parents[1] / "crates/uno/src/koth_default.toml",
            OUT / "rawbridge/target/release/rawbridge", OUT / "koth_ff", OUT / "uno", OUT / "entrapment.fasta"]


def data():
    return [SCIEX / f"{n}{e}" for n in NAMES for e in (".wiff", ".wiff.scan")] + [ORBI / f"{n.replace('TTOF6600', 'Orbitrap')}.mzML" for n in NAMES]


def freeze():
    listed = {line.split("/")[-1].strip(): line.split()[0] for line in open(SCIEX / "SHA256SUMS-picker.txt")}
    record = {str(p): sha(p) for p in [*tools(), *data()]}
    wrong = [p for p, h in record.items() if ".wiff" in p and listed.get(Path(p).name) != h]
    if wrong:
        sys.exit(f"raw files differ from the download list: {wrong}")
    with open(OUT / "frozen_heldout.json", "x") as fh:
        fh.write(json.dumps(record, indent=1) + "\n")
    print(f"{len(record)} entries frozen, 12 raw files equal the download list")


def verify(only=None):
    record = json.loads((OUT / "frozen_heldout.json").read_text())
    if set(record) != {str(p) for p in [*tools(), *data()]}:
        sys.exit("the frozen record does not list the expected files")
    bad = [p for p, h in record.items() if (only is None or only(p)) and sha(p) != h]
    if bad:
        sys.exit(f"changed since the freeze: {bad}")


def prepare(n):
    verify(lambda p: ".mzML" not in p and (".wiff" not in p or n in p))
    if shutil.disk_usage(OUT).free < FREE_GB * 1024**3:
        sys.exit("less than 60 GB free: stopped")
    out = subprocess.run(["bash", HERE / "convert.sh", "profile", SCIEX / f"{n}.wiff"], capture_output=True, text=True)
    print(out.stdout, out.stderr, flush=True)
    if out.returncode or " 0 damaged" not in out.stdout or "levels [1]" not in out.stdout:
        (OUT / f"{n}.DAMAGED").write_text(out.stdout + out.stderr)
        sys.exit(f"DAMAGED OR FAILED: {n}; tell the lead, nothing is searched")
    subprocess.run(["bash", HERE / "features.sh", "profile", n], check=True)


def submit():
    verify()

    def ajs(title, est, cpu, mem, cmd, after=()):
        a = ["ajs", "submit", "--json", "-c", str(cpu), "-m", mem, "-t", "60m", "-p", "uno", "--meta", f"est={est}", "-T", f"uno SCIEX held-out: {title}",
             "-d", "One-time held-out check of uno on SCIEX TripleTOF 6600"]
        for j in after:
            a += ["--after-ok", str(j)]
        return json.loads(subprocess.run([*a, "--", *map(str, cmd)], capture_output=True, text=True, check=True).stdout)["id"]
    short = lambda n: n.replace("LFQ_", "").replace("_DDA_Condition", "").replace("_Sample", "")  # noqa: E731
    ready = [ajs(f"prepare {short(n)}", "8m", 8, "7G", [sys.executable, HERE / "heldout.py", "prepare", n]) for n in NAMES]
    jobs = [ajs(f"search {short(n)} seed {s}", "3m", 8, "4G", ["bash", HERE / "variant_offset.sh", "profile", s, n], ready) for n in NAMES for s in SEEDS]
    jobs += [ajs(f"reference {short(n).replace('TTOF6600', 'Orbitrap')} seed {s}", "6m", 8, "7G",
                 ["bash", HERE / "search.sh", "bundled", s, ORBI / f"{n.replace('TTOF6600', 'Orbitrap')}.mzML"]) for n in NAMES for s in SEEDS]
    print(*ready, *jobs)


def judge(samples=SAMPLES, seeds=SEEDS):
    import numpy as np
    sys.path.insert(0, str(HERE))
    import report as R
    pct = lambda e: f"{e[0]:.2%} ({e[1]:.2%} to {e[2]:.2%})"  # noqa: E731
    errors, shares, sizes = [], [], []
    for seed in seeds:
        new, old = R.ROOT / f"offset/seed{seed}", R.ROOT / f"bundled/seed{seed}"
        pooled, share = [], []
        print(f"\n== seed {seed}")
        for s in samples:
            for c in "AB":
                a, b = name("TTOF6600", c, s), name("Orbitrap", c, s)
                for folder, n in ((new, a), (old, b)):
                    if not (folder / f"{n}.ok").exists():
                        sys.exit(f"missing: {folder / n}")
                g, o = R.accepted(new / a), R.accepted(old / b)
                kinds = [k for k, _ in g.values()]
                pooled += kinds
                share.append(len(g) / len(o))
                print(f"  {c} {s}: {len(g)} groups (" + ", ".join(f"{t} {kinds.count(t)}" for t in (*R.TAGS, "mixed")) + f"), estimate {pct(R.estimate(kinds))}, "
                      f"offset {(new / f'{a}.offset').read_text().strip()} ppm; Orbitrap {len(o)} (ARATH {sum(k == 'ARATH' for k, _ in o.values())}), share {share[-1]:.1%}")
            R.directions(new / name("TTOF6600", "A", s), new / name("TTOF6600", "B", s))
        errors.append(R.estimate(pooled))
        shares.append(float(np.median(share)))
        sizes.append(len(pooled))
        print(f"  POOLED: {len(pooled)} groups, ARATH {pooled.count('ARATH')}, estimate {pct(errors[-1])}; median share {shares[-1]:.1%}")
    e, s, n = float(np.median([x[0] for x in errors])), float(np.median(shares)), float(np.median(sizes))
    verdict = ("INCONCLUSIVE" if n < FEWEST else "NOT SUPPORTED" if e > ERROR else "WORKS" if s >= SHARE else "VALID BUT WEAK")
    print(f"\nMedian seed: estimate {e:.3%} (limit {ERROR:.1%}), median share {s:.1%} (limit {SHARE:.0%}), {n:.0f} groups (at least {FEWEST})\nVERDICT: {verdict}")


if __name__ == "__main__":
    stage, *arg = sys.argv[1:]
    if stage == "judge":
        verify()
        print("frozen entries unchanged")
        judge()
    elif stage == "rehearse":
        judge(("Alpha_01",), (0,))
    else:
        {"freeze": freeze, "submit": submit, "prepare": prepare}[stage](*arg)
