# Look-only step after the FAIL (hypotheses written 2026-12-28 before each check; failed ones stay)

Questions: end of agent-teams/projects/uno/notes/2026-12-28-rt-curve-fix.md. No engine change, no threshold chosen, C, A and B cannot confirm anything any more.
Known before writing: round.txt; two full logs (Astral 100ng_rep3 and HeLa 5 min 09734, seed 0, new); the lead's three logs; offline.txt (koth 200pg_rep1: today 0.03-1.27 min off, all 0.33-1.68).

## From the 288 old and 288 new logs (question 3, part of question 1)
Definitions. Share = pairs on the first curve / anchors. Chance share = 2 x 0.3 min / RT range of the features (random anchors evenly spread; the last window is 0.3 min).
Excess = (share - chance) / (1 - chance), a rough estimate of the share of true anchors. Outcome per search: depth at 5% new / old, better >= 1.10, worse <= 0.90, else same.
- L1. Astral anchors are mostly random: excess of the new curve under 0.15 in most Astral searches, over 0.5 in HeLa 5 min and FAIMS.
- L2. The excess does NOT tell better from worse over all sets: long runs also have a low excess and gain. (The lead's lead would need it to.) AUC for better against worse under 0.7.
- L3. The number of anchors on the curve relative to chance in standard deviations, or the RT range alone, separates the sets, but only because it names the data set: within B and within C it says little (AUC 0.4-0.65).
- L4. New curve with fewer pairs than the old one = worse. Within B, new pairs / old pairs has an AUC of at least 0.7.
- L5. The harm comes through a wider first RT sigma: in worse searches the first stage's rt_sig is larger with the new curve than with the old.

## From anchors (questions 1 and 2)
- R1. The new curve is wrong on Astral, not only noisier: median distance to the reference over the anchors at least 3 times the old one's.
- R2. The error sits at both ends (first and last fifth of the anchors), where true anchors are rare.
- R3. The part that does it is the narrowing around the curve, not the pool (all or last) and not the sloped ends: `last` and `all` with flat ends are as wrong as `all`.
  Reason: the 2.5 min start is almost half of an 11 min gradient; a free curve fitted there follows the random anchors, a straight line cannot.
- R4. With the steps scaled to the RT range the narrowing would do no harm on Astral. (Only checked, not proposed by default.)
