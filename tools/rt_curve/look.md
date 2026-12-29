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

## Results from the logs (look_logs.py, look_logs.txt; table experiments/rt_curve/look_logs.tsv)
- L1 holds for Astral (excess under 0.15 in 60 of 72 searches, median 13%) and HeLa 5 min (median 57%), fails for FAIMS (46%, not over 50%).
- L2 holds. Long runs have an even lower excess (median 2.7% C base, 3.6% A base) and gain. A low share of true anchors is therefore not what sets Astral apart; it does not explain the harm alone.
- L3 holds. RT range and enrichment over chance separate all sets (AUC 0.94, 0.95), but every worse search is an Astral one and every better search outside Astral is a long run, so any number that names the data set does this.
  Within Astral (9 better, 35 worse) they give 0.47 and 0.61. C and A have no worse search, so nothing can be tested there.
- L4 fails: new pairs / old pairs has AUC 0.55 within Astral.
- L5 fails as an explanation: the first rt_sig is larger in 28 of 35 worse searches, but also in 7 of 9 better ones and 18 of 28 unchanged ones.

## Measures for R1-R4 (fixed before the table was run on Astral)
Ref A, the curve of the best old search, grew out of an old first curve and so favours it. Therefore also ref B: anchors of proteins in the own-1% lists of both the best old and the best new search;
a curve is better if more of them lie within 0.3 min. R1 counts as shown only if both agree. Variants: today, all, last, each with and without the sloped ends; "start 0.3" for R4 (line search and one bent step at 0.3 min).
Known when written: the port was tried on three HeLa/FAIMS searches; no Astral curve had been looked at.

## Results R1-R4 (look_curves.txt; 108 of 108 repeats byte-identical, both first curves reproduced in 108 of 108, look_check.txt)
- R1 fails as written: over all anchors the new curve is 0.179 min from ref A, the old one 0.130 (x1.4, not x3). But it is wrong, not only noisier, in one part, and both references agree there (R2).
- R2 holds for the early end only. First fifth of the anchors: 0.72 min off against 0.11; likely right anchors within 0.3 min 13% against 21%. The other four fifths are alike (last fifth 0.18 against 0.13; 20% both).
- R3 holds. Flat ends or `last` are as wrong in the first fifth (0.79-0.92 min; 12-13%). The sloped ends on today's curve cost little (22.2% > 22.1%). The bent narrowing from the 2.5 min start does it.
- R4 holds offline: line search and one bent step at 0.3 min gives 22.2% overall and 21% in the first fifth, as today; it is 0.013 min farther from ref A (which favours today).
- HeLa 5 min and FAIMS: all variants alike.

## Follow-up, written before its check
- S1. The error in the first fifth has one sign in most Astral searches (a systematic effect of the wide start, not random scatter).
- S2. It goes with the harm: the change of the B share in the first fifth has a Spearman of at least 0.4 with log(depth new / old), and is larger in worse than in same searches.
- S3. "start 0.3" removes it in at least 28 of the 35 worse searches (first-fifth distance to ref A within 0.1 min of today's).
- S4. On the 18 saved long-run sets "start 0.3" loses the gain (worst tenth to the reference nearer to today's 52 min than to the 8.8 min of `all`): one fixed narrow start cannot serve both, the start has to depend on the run length.

## Results S1-S4 (look_follow.txt)
- S1 holds. In the first fifth the curve is too late, in one direction: more than 0.3 min above ref A in 51 of 72 Astral searches, below in 1 (today 10 and 0). The 2.5 min start is already too late there in 69 of 72; today's straight-line steps mostly repair it, the bent steps keep it.
- S2 holds, moderately: Spearman 0.41 (B share), -0.46 (distance). Over 0.3 min farther than today in 29 of 35 worse, 11 of 28 same and 5 of 9 better searches. So it explains most of the harm, not every search.
- S3 fails, just: "start 0.3" is within 0.1 min of today in 27 of 35 worse searches, not the 28 asked for (`all`: 3).
- S4 holds. On the 18 long-run sets the worst tenth is 50.8 (today), 9.1 (`all`), 43.9 min ("start 0.3").

## Reading
The 2.5 min start is a quarter of an 11 min run on each side. At the early end it cannot reach below the first peptides, so random anchors lie only above the relation and pull the curve late. (Likely mechanism, fits S1; not isolated by a test of its own.)
HeLa 5 min is even shorter and unharmed: more than half of its anchors are true. Long runs have few true anchors but 2.5 min is under 2% of the run. The harm needs both: a wide start for the run length AND few true anchors.
Not shown: that a better first curve also gives the depth back. That needs searches.
