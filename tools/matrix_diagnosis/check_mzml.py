#!/usr/bin/env python3
"""Find damaged spectra in mzML files: check_mzml.py FILE ..

Damaged: no peaks, m/z out of order, an intensity above 1e13 or not finite, or arrays that
do not decode. The spectrum count must match the file's own spectrumList count."""
import base64
import re
import sys
import zlib

import numpy as np

LIMIT = 1e13
ARRAY = re.compile(rb"<binaryDataArray\b.*?</binaryDataArray>", re.S)


def problem(block):
    found = {}
    for a in ARRAY.findall(block):
        kind = "mz" if b"MS:1000514" in a else "intensity" if b"MS:1000515" in a else None
        if kind:
            raw = base64.b64decode(re.search(rb"<binary>(.*?)</binary>|<binary/>", a, re.S)[1] or b"")
            if b"MS:1000574" in a and raw:
                raw = zlib.decompress(raw)
            found[kind] = np.frombuffer(raw, "<f8" if b"MS:1000523" in a else "<f4")
    mz, inten = found["mz"], found["intensity"]
    if len(mz) != len(inten):
        return f"{len(mz)} m/z values but {len(inten)} intensities"
    if not len(mz):
        return "no peaks"
    if not (np.isfinite(mz).all() and np.isfinite(inten).all()):
        return "value not finite"
    if inten.max() > LIMIT:
        return f"intensity {inten.max():.1e}"
    if (np.diff(mz) < 0).any():
        return "m/z out of order"


def damage(path):
    """(number of spectra, [description of each damaged one])"""
    n, bad, buf, expected = 0, [], b"", None
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 24):
            buf += chunk
            if expected is None and (m := re.search(rb'<spectrumList[^>]*count="(\d+)"', buf)):
                expected = int(m[1])
            *blocks, buf = buf.split(b"</spectrum>")
            for b in blocks:
                b = b[b.rindex(b"<spectrum "):]
                n += 1
                try:
                    p = problem(b)
                except Exception as e:  # an undecodable spectrum is a finding, not a crash
                    p = f"unreadable ({type(e).__name__})"
                if p:
                    name = re.search(rb'\bid="([^"]*)"', b)
                    level = re.search(rb'accession="MS:1000511"[^>]*value="(\d+)"', b)
                    level = f" MS{level[1].decode()}" if level else ""
                    bad.append(f"{name[1].decode() if name else f'spectrum {n}'}{level}: {p}")
    if n != expected:
        bad.append(f"{n} spectra read, file declares {expected}")
    return n, bad


if __name__ == "__main__":
    hits = 0
    for f in sys.argv[1:]:
        n, bad = damage(f)
        hits += bool(bad)
        print(f"{f}: {n} spectra, {len(bad)} damaged", *bad, sep="\n  ")
    sys.exit(bool(hits))
