#!/usr/bin/env python3
"""control.py SET ARM NAME | submit: option OFF with the frozen binary against the old long-run search at seed 0

Asked for by the lead at the go, before the judge: 'old' on C and A comes from an earlier binary. The frozen files are only imported."""
import csv
import json
import subprocess
import sys
from pathlib import Path

import run as X

RUNS = [("C", "base", "TechAE_D01"), ("C", "t100", "TechAE_C04"), ("A", "base", "B_Sample_Alpha_01")]


def rows(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(kind, arm, name):
    table, fasta, config, model = X.inputs(kind, arm, name, 0)
    old = Path(str(table).removesuffix(".features.tsv") + ".proteins.tsv")
    new = X.OUT / f"control/{kind}.{arm}.{name}.proteins.tsv"
    new.parent.mkdir(exist_ok=True)
    cmd = [X.UNO, "--features", table, "--fasta", fasta, "--config", config, "--seed", 0, "--out-proteins", new, *(["--rt-model", model] if model else [])]
    with open(f"{new}.log", "w") as log:
        subprocess.run(list(map(str, cmd)), env=X.env(), stdout=log, stderr=subprocess.STDOUT, check=True)
    assert not json.loads(Path(f"{new}.manifest.json").read_text())["effective_config"]["scoring"].get("rt_curve_bend", False)
    a, b = rows(old), rows(new)
    cols = sorted({k for r in a[:1] + b[:1] for k in r})
    differ = [k for k in cols if [r.get(k) for r in a] != [r.get(k) for r in b]]
    res = dict(run=[kind, arm, name], old=str(old), rows=[len(a), len(b)], bytes_equal=old.read_bytes() == new.read_bytes(), columns_that_differ=differ, holds=bool(a) and len(a) == len(b) and set(differ) <= {"mean_rt_diff"})
    Path(f"{new}.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res))
    sys.exit(not res["holds"])


if __name__ == "__main__":
    if sys.argv[1] == "submit":
        for r in RUNS:
            print(subprocess.run(["ajs", "submit", "--json", "--class", "background", "-c", "8", "-m", X.MEM[r[:2]], "-t", "45m", "-p", "uno", "--meta", "est=8m", "-T", "uno RT curve, control option off: " + " ".join(r),
                                  "-d", "Frozen binary with the option off must repeat the old long-run search before the judge runs", "--", "python3", str(Path(__file__).resolve()), *r], capture_output=True, text=True, check=True).stdout.strip()[:200])
    else:
        main(*sys.argv[1:])
