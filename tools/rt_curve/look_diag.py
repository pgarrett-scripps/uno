#!/usr/bin/env python3
"""look_diag.py UNIT SEED | submit: a finished old set B search again with the diagnostic binary of exp/seed-collapse, to save its anchors and curves

Agreed with the lead: no new result. The protein table must be byte-identical to the finished search, otherwise the search is listed and left out."""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import run as X

OUT = X.OUT / "look_diag"


def main(unit, seed):
    d = OUT / f"{unit}.{seed}"
    if (d / "ok").exists():
        return print("exists")
    part = Path(f"{d}.part")
    if part.exists():
        shutil.rmtree(part)  # own unfinished attempt
    (part / "diag").mkdir(parents=True)
    table, fasta, config, model = X.inputs("B", "base", unit, seed)
    cmd = [X.E / "seed_collapse/uno_diag", "--features", table, "--fasta", fasta, "--config", config, "--rt-model", model, "--seed", seed, "--out-proteins", part / "proteins.tsv"]
    with open(part / "log", "w") as log:
        subprocess.run(list(map(str, cmd)), env=X.env() | {"UNO_DIAG_DIR": str(part / "diag")}, stdout=log, stderr=subprocess.STDOUT, check=True)
    same = (part / "proteins.tsv").read_bytes() == (X.F / f"harm/search/base.{unit}.{seed}.tsv").read_bytes()
    (part / ("ok" if same else "DIFFERS")).touch()
    part.rename(d)
    print("identical to the finished search" if same else "DIFFERS from the finished search")


if __name__ == "__main__":
    if sys.argv[1] != "submit":
        main(*sys.argv[1:])
    else:
        ids, file = [], X.OUT / "jobs.look_diag"
        if file.exists():
            sys.exit("already submitted")
        for s in X.SEEDS:
            for u in X.UNITS:
                r = subprocess.run(["ajs", "submit", "--json", "--class", "background", "-c", "8", "-m", "3584M" if "faims" in u else "3G", "-t", "45m", "-p", "uno", "--meta", "est=4m", "-T", f"uno RT curve, save anchors: {u} {s}",
                                    "-d", "Repeats a finished search to save its RT anchors, to explain why the bent curve hurts Astral", "--", "/usr/bin/python3", str(Path(__file__).resolve()), u, str(s)], capture_output=True, text=True, check=True)
                ids.append(json.loads(r.stdout)["id"])
        file.write_text(" ".join(map(str, ids)) + "\n")
        print(len(ids), "jobs", ids[0], "to", ids[-1])
