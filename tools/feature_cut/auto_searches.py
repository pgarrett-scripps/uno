#!/usr/bin/env python3
"""auto_searches.py: every search of auto.py on its own, without the median over seeds. No mark.

Written AFTER auto.py had printed PASS for both rules. A unit's ratio there is a median over three seeds, so one bad
search in three does not show, not even in mark 5. Same tables, rules and ratios."""
import statistics as st

import auto as T

sets, _ = T.read()
print("set, policy: searches; ratio to the reference (A, C: t100, B: base) in own 1% and depth 5%: median, lowest, how many under 0.90, under 0.50")
low = []
for name, (arms, ref, units) in sets.items():
    pol = T.policies(arms)
    for p in ("R1", "R1 same seed", "R2", "R2 same seed", "always base", "always t100"):
        text = []
        for key in ("n1", "d5"):
            v = {(k, s): T.quotient(u[pol[p](u, s)[0]][key], u[ref, s][key]) for k, u in units.items() for s in T.SEEDS}
            text.append(f"{st.median(v.values()):.3f}, {min(v.values()):.3f}, {sum(x < 0.9 for x in v.values())}, {sum(x < 0.5 for x in v.values())}")
            low += [(name, p, key, T.label(k), s, pol[p](units[k], s)[0][0], units[k][pol[p](units[k], s)[0]][key], units[k][ref, s][key], x) for (k, s), x in v.items() if x < 0.9 and p[0] == "R"]
        print(f"  {name} {p:13} {len(units) * 3:3} | own 1% {text[0]} | depth 5% {text[1]}")
print("\nsearches under 0.90: set, policy, measure, unit, reported seed, cut reported, its value, the reference's, ratio")
for x in low:
    print("  " + " | ".join(map(str, x[:-1])) + f" | {x[-1]:.3f}")
