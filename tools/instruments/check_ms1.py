#!/usr/bin/env python3
"""Conversion summary of centroided MS1 mzML files: check_ms1.py FILE .."""
import re
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1] / "matrix_diagnosis")]
import check_mzml  # noqa: E402
from sum_drift import ARRAY, load  # noqa: E402

for f in sys.argv[1:]:
    n, bad = check_mzml.damage(f)
    rt, count, low, high, tic, level, profile, zero, buf = [], [], [], [], [], set(), 0, 0, b""
    with open(f, "rb") as fh:
        while chunk := fh.read(1 << 24):
            *blocks, buf = (buf + chunk).split(b"</spectrum>")
            for b in blocks:
                b = b[b.rindex(b"<spectrum "):]
                a = ARRAY.findall(b)
                mz, y = (load(next(x for x in a if t in x)) for t in (b"MS:1000514", b"MS:1000515"))
                level.add(int(re.search(rb'MS:1000511"[^>]*value="(\d+)"', b)[1]))
                profile += b"MS:1000128" in b
                t = re.search(rb'MS:1000016"[^>]*value="([^"]+)"[^>]*unitName="(\w+)"', b)
                rt.append(float(t[1]) / (60 if t[2] == b"second" else 1))
                count.append(len(mz)); low.append(min(mz, default=np.inf)); high.append(max(mz, default=-np.inf)); tic.append(y.sum()); zero += int((y <= 0).sum())
    q = lambda x: "/".join(f"{v:.0f}" for v in np.percentile(x, [5, 50, 95]))  # noqa: E731
    rt = np.array(rt)
    print(f"{Path(f).stem}: {n} spectra, levels {sorted(level)}, {profile} profile, {len(bad)} damaged, {zero} zero-intensity peaks\n"
          f"  RT {rt.min():.2f}-{rt.max():.2f} min, in order {bool((np.diff(rt) >= 0).all())}, cycle {np.median(np.diff(rt)) * 60:.2f} s (95% {np.percentile(np.diff(rt), 95) * 60:.2f}); "
          f"peaks per scan (5/50/95%) {q(count)}; m/z {min(low):.1f}-{max(high):.1f}; summed intensity {sum(tic):.3g}")
    print(*("  " + b for b in bad[:5]), sep="\n") if bad else None
