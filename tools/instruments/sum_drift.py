#!/usr/bin/env python3
"""Sum the drift bins of combined ion mobility scans: sum_drift.py < in.mzML > out.mzML

Input: rawbridge/msconvert mzML with --combineIonMobilitySpectra --noindex, profile data. A scan
holds the bins one after another on one m/z grid; intensities at equal m/z are added, so the
result is the profile spectrum without mobility and the total stays the same (checked). Peaks
must be picked after this step: the picker works inside each bin and leaves unsorted spectra."""
import base64
import re
import sys
import zlib

import numpy as np

ARRAY = re.compile(rb"\s*<binaryDataArray\b.*?</binaryDataArray>", re.S)
BINARY = re.compile(rb"<binary>(.*?)</binary>|<binary/>", re.S)


def load(a):
    raw = base64.b64decode(BINARY.search(a)[1] or b"")
    raw = zlib.decompress(raw) if b"MS:1000574" in a and raw else raw
    return np.frombuffer(raw, "<f8" if b"MS:1000523" in a else "<f4")


def store(a, values):
    raw = np.asarray(values, "<f8" if b"MS:1000523" in a else "<f4").tobytes()
    text = base64.b64encode(zlib.compress(raw, 4) if b"MS:1000574" in a else raw)
    a = re.sub(rb'encodedLength="\d+"', b'encodedLength="%d"' % len(text), a, count=1)
    return BINARY.sub(lambda _: b"<binary>" + text + b"</binary>", a, count=1)


def summed(block):
    arrays = ARRAY.findall(block)
    mz = next(a for a in arrays if b"MS:1000514" in a)
    inten = next(a for a in arrays if b"MS:1000515" in a)
    x, y = load(mz), load(inten).astype(float)
    grid, at = np.unique(x, return_inverse=True)
    total = np.bincount(at, y, len(grid))
    assert len(x) == len(y) and np.isclose(total.sum(), y.sum())
    block = re.sub(rb'defaultArrayLength="\d+"', b'defaultArrayLength="%d"' % len(grid), block, count=1)
    start, stop = ARRAY.search(block).start(), [m.end() for m in ARRAY.finditer(block)][-1]
    block = block[:start] + store(mz, grid) + store(inten, total) + block[stop:]
    return re.sub(rb'<binaryDataArrayList count="\d+"', b'<binaryDataArrayList count="2"', block, count=1), len(x), len(grid)


def main():
    buf, n, before, after = b"", 0, 0, 0
    while chunk := sys.stdin.buffer.read(1 << 24):
        buf += chunk
        *blocks, buf = buf.split(b"</spectrum>")
        for b in blocks:
            at = b.rindex(b"<spectrum ")
            new, k, m = summed(b[at:])
            sys.stdout.buffer.write(b[:at] + new + b"</spectrum>")
            n, before, after = n + 1, before + k, after + m
    sys.stdout.buffer.write(buf)
    print(f"{n} scans, {before / max(n, 1):.0f} points a scan summed to {after / max(n, 1):.0f}", file=sys.stderr)


if __name__ == "__main__":
    main()
