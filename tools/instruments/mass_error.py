#!/usr/bin/env python3
"""Mass error of a run without searching it: mass_error.py ORBITRAP_BASE FILE.mzML [N]

Takes the N most intense peptide ions that the Orbitrap search of the same sample accepted (in a
protein at uno's own 1%, in the ensemble) and looks in every MS1 scan for a peak within 60 ppm
whose next isotope peak (+1.00335/z, same window) is there with 0.2 to 5 times its intensity.
Reports the error of the most intense such pair of each ion. Random pairs spread evenly over the
window, so a real signal is a peak in the histogram; isotope spacing errors need no calibration."""
import gzip
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from report import accepted  # noqa: E402
from sum_drift import ARRAY, load  # noqa: E402

RESIDUE = dict(G=57.021464, A=71.037114, S=87.032028, P=97.052764, V=99.068414, T=101.047679, C=160.030649, L=113.084064, I=113.084064, N=114.042927,
               D=115.026943, Q=128.058578, K=128.094963, E=129.042593, M=131.040485, H=137.058912, F=147.068414, R=156.101111, Y=163.063329, W=186.079313)
WINDOW, STEP = 60.0, 1.003355


def targets(base, n):
    member = {m for _, ms in accepted(base).values() for m in ms}
    good = set()
    with gzip.open(f"{base}.scores.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["decoy"] == "0" and r["in_ensemble"] == "1" and float(r["deviation"]) < 4 and any(p in member for p in r["proteins"].split(";")):
                good.add(r["peptide"])
    out = []
    with open(f"{base}.lfq.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            z = int(r["charge"])
            if r["decoy"] == "0" and r["peptide"] in good and 2 <= z <= 3 and set(r["peptide"]) <= RESIDUE.keys():
                mz = (sum(RESIDUE[a] for a in r["peptide"]) + 18.010565) / z + 1.007276
                if 400 < mz < 1200:
                    out.append((float(list(r.values())[-1]), mz, z, float(r["rt"])))
    out.sort(reverse=True)
    return np.array(out[:n])


def main(base, path, n=1500):
    t = targets(Path(base), int(n))
    mz, z = t[:, 1], t[:, 2]
    best = np.zeros((len(t), 4))  # intensity, error, spacing error, scan
    buf, scan = b"", 0
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 24):
            *blocks, buf = (buf + chunk).split(b"</spectrum>")
            for b in blocks:
                b = b[b.rindex(b"<spectrum "):]
                if b'MS:1000511" name="ms level" value="1"' not in b:
                    continue
                scan += 1
                a = ARRAY.findall(b)
                x, y = (load(next(i for i in a if k in i)).astype(float) for k in (b"MS:1000514", b"MS:1000515"))
                if len(x) < 2:
                    continue
                lo, hi = np.searchsorted(x, mz * (1 - WINDOW / 1e6)), np.searchsorted(x, mz * (1 + WINDOW / 1e6))
                for i in np.flatnonzero(hi > lo):
                    k = lo[i] + int(np.argmax(y[lo[i]:hi[i]]))
                    if y[k] <= best[i, 0]:
                        continue
                    want = x[k] + STEP / z[i]
                    p, q = np.searchsorted(x, [want * (1 - WINDOW / 1e6), want * (1 + WINDOW / 1e6)])
                    if q > p:
                        j = p + int(np.argmax(y[p:q]))
                        if 0.2 < y[j] / y[k] < 5:
                            best[i] = y[k], (x[k] / mz[i] - 1) * 1e6, (x[j] / want - 1) * 1e6, scan
    b = best[best[:, 0] > 0]
    print(f"{Path(path).stem}: {scan} MS1 scans, {len(b)} of {len(t)} ions found")
    for name, e in (("mass error", b[:, 1]), ("isotope spacing error", b[:, 2])):
        h, edges = np.histogram(e, np.arange(-WINDOW, WINDOW + 1, 5))
        top = edges[h.argmax()] + 2.5
        near = e[abs(e - top) < 15]
        near = e[abs(e - np.median(near)) < 15]
        mid, floor = np.median(near), np.sort(h)[: len(h) // 2].mean()
        print(f"  {name}: centre {mid:+.1f} ppm, SD {1.4826 * np.median(abs(near - mid)):.1f} ppm, {len(near) / len(e):.0%} within 15 ppm of it; mean of the lower half of the 5 ppm bins {floor:.0f}")
        print("   ", " ".join(f"{c}" for c in h))


if __name__ == "__main__":
    main(*sys.argv[1:])
