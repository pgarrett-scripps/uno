#!/usr/bin/env python3
"""Judge the PSM-anchor benchmark. Written before any search.

Unit: one run, median over seeds 0-2. Present: human or E. coli proteins; absent: yeast.
Depth: most present proteins at an entrapment ratio (yeast scaled by database size, over
present) at or below the threshold, yeast first within score ties. Run from the repo."""
import csv
import math
import random
import re
import statistics as st
import sys

import run as R

SEEDS, EXPECT = (0, 1, 2), 20


def species(names):
    return {s for s in ("HUMAN", "ECOLI", "YEAST") if any(f"_{s}" in n for n in names)}


count = {s: 0 for s in ("HUMAN", "ECOLI", "YEAST")}
with open(R.FASTA) as fh:
    for line in fh:
        if line[0] == ">":
            for s in species([line.split()[0]]):
                count[s] += 1
SCALE = (count["HUMAN"] + count["ECOLI"]) / count["YEAST"]


def estimate(present, absent):
    return absent * (1 + SCALE) / (present + absent) if present + absent else float("nan")


def score(arm, seed, run):
    rows, own = [], []
    with open(R.OUT / "uno" / arm / f"{run}.{seed}.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["decoy"] != "0":
                continue
            members = r["group_members"].split(";")
            s = species(members)
            if not s or ("YEAST" in s and len(s) > 1):
                continue
            present = "YEAST" not in s
            rows.append((-float(r["binomial_score"]), present))
            if float(r["q_value"]) <= 0.01:
                own.append((members, present))
    rows.sort()
    p = a = d1 = d5 = 0
    for _, present in rows:
        p += present
        a += not present
        if p:
            d1, d5 = (p if a * SCALE / p <= 0.01 else d1), (p if a * SCALE / p <= 0.05 else d5)
    return dict(d1=d1, d5=d5, own=own, p=sum(x for _, x in own), a=sum(not x for _, x in own))


def msms_proteins(run):
    with open(R.OUT / "msms" / run / "results.sage.tsv") as fh:
        return {p for r in csv.DictReader(fh, delimiter="\t") if r["label"] == "1" and float(r["protein_q"]) <= 0.01
                for p in r["proteins"].split(";")}


missing = [f"{a}:{s}:{r}" for a in ("base", "anchors") for s in SEEDS for r in R.RUNS
           if not (R.OUT / "uno" / a / f"{r}.{s}.tsv").exists()]
if missing or len(R.RUNS) != EXPECT:
    sys.exit(f"{len(missing)} searches missing")
D = {(a, s, r): score(a, s, r) for a in ("base", "anchors") for s in SEEDS for r in R.RUNS}
short = {r: re.sub(r"_150304.*ecoli_(.).*", r"_\1", r) for r in R.RUNS}

med = {(a, r, k): st.median(D[a, s, r][k] for s in SEEDS) for a in ("base", "anchors") for r in R.RUNS for k in ("d1", "d5")}
ratio = {k: {r: med["anchors", r, k] / max(1, med["base", r, k]) for r in R.RUNS} for k in ("d1", "d5")}
var = {r: st.variance(math.log(max(1, D["base", s, r]["d5"])) for s in SEEDS) for r in R.RUNS}
rng = random.Random(0)
median_sd = st.pstdev(st.median(rng.gauss(0, 1) for _ in SEEDS) for _ in range(20000))
se = math.sqrt(st.mean(var.values())) * median_sd * math.sqrt(2)  # seed spread pooled over the 20 runs

print("CHECKS BEFORE JUDGING")
same = all((R.OUT / "uno/next" / f"{r}.0.tsv").read_bytes() == (R.OUT / "uno/base" / f"{r}.0.tsv").read_bytes() for r in R.SHUFFLED)
print(f"1 no flag, byte-identical to next on {len(R.SHUFFLED)} runs: {'pass' if same else 'FAIL'}")
shuffled_ok = True
for r in R.SHUFFLED:
    b, x = (st.median(score(a, s, r)["d5"] for s in SEEDS) for a in ("base", "shuffled"))
    z = math.log(max(1, x) / max(1, b)) / se
    shuffled_ok &= z <= 3
    print(f"2 shuffled anchors {short[r]}: 5% depth {b:.0f} > {x:.0f} ({z:+.1f} SE, limit +3)")
print("  ", "pass" if shuffled_ok else "FAIL")
bad = total = 0
pep = {"YEAST": 0, "rest": 0}
for r in R.RUNS:
    with open(R.OUT / "msms" / r / "anchors.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            total += 1
            bad += species(row["proteins"].split(";")) == {"YEAST"}
share = bad / total
print(f"3 yeast anchors: {bad} of {total} = {share:.2%}; estimated wrong {share * (1 + SCALE):.2%}: "
      f"{'pass' if share <= 0.01 else 'FAIL'} (limit 1% yeast)")

boot = sorted(st.median(ratio["d5"][r] for r in rng.choices(R.RUNS, k=len(R.RUNS))) for _ in range(10000))


def own(arm, runs=R.RUNS):
    v = [D[arm, s, r] for s in SEEDS for r in runs]
    return sum(x["p"] for x in v), sum(x["a"] for x in v)


print("\nrun | 1% depth base > anchors | 5% depth | own 1% list present, yeast")
for r in R.RUNS:
    print(f"{short[r]} | {med['base', r, 'd1']:.0f} > {med['anchors', r, 'd1']:.0f} ({ratio['d1'][r]:.3f}) | "
          f"{med['base', r, 'd5']:.0f} > {med['anchors', r, 'd5']:.0f} ({ratio['d5'][r]:.3f}) | {own('base', [r])} > {own('anchors', [r])}")
e0, e1 = estimate(*own("base")), estimate(*own("anchors"))


def mark_b(draws=10000):
    """Error ratio anchors/base on own 1% lists, runs resampled in pairs, seeds kept together."""
    t = [(*own("base", [r]), *own("anchors", [r])) for r in R.RUNS]

    def ratio_of(rows):
        p0, a0, p1, a1 = map(sum, zip(*rows))
        base, new = estimate(p0, a0), estimate(p1, a1)
        return new / base if base else (math.inf if new else 1.0)
    v = sorted(ratio_of(rng.choices(t, k=len(t))) for _ in range(draws))
    rr, lo, hi = ratio_of(t), v[int(draws * 0.025)], v[int(draws * 0.975) - 1]
    return rr, lo, hi, "FAIL" if rr > 1.10 and lo > 1 else "SHOWN" if hi <= 1.50 else "NOT SHOWN"


lost = [short[r] for r in R.RUNS if ratio["d5"][r] < 0.95 and math.log(max(ratio["d5"][r], 1e-9)) < -3 * se]
m1, m5 = st.median(ratio["d1"].values()), st.median(ratio["d5"].values())
a_ok = m1 > 1 and m5 > 1 and boot[250] > 1
print("\nJUDGED")
print(f"a median ratio at 1% x{m1:.3f}, at 5% x{m5:.3f} ({boot[250]:.3f}-{boot[9749]:.3f}): {'pass' if a_ok else 'FAIL'}")
br, blo, bhi, b_mark = mark_b()
print(f"b estimated error of own 1% lists {e0:.2%} > {e1:.2%}, ratio {br:.2f} ({blo:.2f}-{bhi:.2f}): {b_mark}")
print(f"c runs losing more than 5% and 3 SE (SE {se:.3f}): {', '.join(lost) or 'none'}: {'pass' if not lost else 'FAIL'}")

print("\nREPORTED")
for arm, seeds in (("base", SEEDS), ("anchors", SEEDS), ("block", (0,))):
    if not all((R.OUT / "uno" / arm / f"{r}.{s}.tsv").exists() for r in R.RUNS for s in seeds):
        continue
    new, wall, sig, res = [], [], [], []
    for r in R.RUNS:
        known = msms_proteins(r)
        for s in seeds:
            v = D.get((arm, s, r)) or score(arm, s, r)
            D[arm, s, r] = v
            x = [p for m, p in v["own"] if not known & set(m)]
            new.append((sum(x), len(x) - sum(x)))
            log = (R.OUT / "uno" / arm / f"{r}.{s}.tsv.log").read_text()
            t = re.search(r"Elapsed .*: ([\d:.]+)", log).group(1).split(":")
            wall.append(sum(float(q) * 60 ** i for i, q in enumerate(reversed(t))))
            sig += [float(q) for q in re.findall(r"rt_sig = ([\d.]+)|rt_sig ([\d.]+)", log)[0] if q][:1] if "rt_sig" in log else []
            res += [float(q) for q in re.findall(r"median \|residual\| = ([\d.]+)", log)[:1]]
    v = [D[arm, s, r] for s in seeds for r in R.RUNS]
    p, a = sum(q[0] for q in new), sum(q[1] for q in new)
    lists = [x["p"] + x["a"] for x in v]
    print(f"{arm}: median own 1% list {st.median(lists):.0f}, estimated error {estimate(sum(x['p'] for x in v), sum(x['a'] for x in v)):.2%}; "
          f"not in the MS/MS 1% list: median {st.median(sum(q) for q in new):.0f}, estimated error {estimate(p, a):.1%}; "
          f"RT sigma {st.median(sig) if sig else float('nan'):.2f}, median residual {st.median(res) if res else float('nan'):.2f} min; wall {st.median(wall):.0f} s")
print("MS/MS 1% proteins per run, median:", round(st.median(len(msms_proteins(r)) for r in R.RUNS)))
checks = same and shuffled_ok and share <= 0.01
if not checks:
    verdict = "NOT JUDGED, a check failed"
elif a_ok and not lost and b_mark != "FAIL":
    verdict = "PASS (opt-in, unconfirmed: IonStar is development data)" if b_mark == "SHOWN" else "INCONCLUSIVE, no merge"
else:
    verdict = "FAIL"
print("\nVERDICT:", verdict)
