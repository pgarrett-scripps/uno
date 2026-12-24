#!/usr/bin/env python3
"""submit.py AFTER: the 90 development searches in ajs's background class, base and t100 first, one job each"""
import json
import subprocess
import sys
from pathlib import Path

RUNS = ["B_Sample_Alpha_01", "A_Sample_Beta_01", "B_Sample_Beta_01", "A_Sample_Gamma_01", "B_Sample_Gamma_01"]
out = Path.home() / "Repos/uno-next/experiments/feature_cut/jobs"
if out.exists():
    sys.exit(f"{out} exists: already submitted")
ids = []
for arms in (("base", "t100"), ("clean", "t200", "t50", "r25")):
    for seed in range(3):
        for run in RUNS:
            for arm in arms:
                a = ["ajs", "submit", "--json", "--class", "background", "--after", sys.argv[1], "-c", "8", "-m", "8G", "-t", "45m", "-p", "uno", "--meta", "est=8m",
                     "-T", f"uno feature cut: {arm} {run} seed {seed}", "-d", "Does an intensity cut before the search help uno on Orbitrap runs",
                     "--", "bash", str(Path(__file__).resolve().parent / "search.sh"), arm, str(seed), f"LFQ_Orbitrap_DDA_Condition_{run}"]
                ids.append(json.loads(subprocess.run(a, capture_output=True, text=True, check=True).stdout)["id"])
                out.write_text(" ".join(map(str, ids)) + "\n")
print(len(ids), "jobs", ids[0], "to", ids[-1])
