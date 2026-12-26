# Why single uno searches collapse by seed (diagnosis, 2026-12-26)

**Answer.** uno's first RT curve often covers only part of the gradient, and is flat after its last point. Whether the search recovers from that is partly luck.
The seed decides through two parts together: the decoys (which peptides become anchors) and the RT fit's own seed (which stretch of the curve survives).
Without an intensity cut long runs recover less often, because more random matches hide the proteins of the covered part.

Bad = own-1% groups under half of the best seed of the same run and table. 83 searches, all hypotheses and the ones that failed: `hypotheses.md`.
Engine: the code of binary 05880d00 plus debug output (`crates/uno-core/src/diag.rs`), off unless `UNO_DIAG_DIR` or `UNO_DIAG_CAL` is set. Never to be merged.

## Control
35 of 35 same-seed searches give the finished protein table byte for byte: 4 with the old binary and half the threads, 30 with debug output, 1 with the debug build and output off.
So the seed is the cause, not threading, and the debug build changes nothing.

## 1. First stage that breaks (`q1_first_curve.txt`, `q1b_first_curve.txt`)
uno finds proteins by mass alone, takes their peptides as anchors, and fits predicted against observed RT with RANSAC. Share of the anchors that this first curve covers:

| run | bad seeds | good seeds | first stage that differs |
|---|---|---|---|
| A05 | 19%, 34% | 58% | first RT curve |
| E04 | 35% | 52%, 75% | first RT curve |
| C02, top 100k | 34%, 40% | 48% | first RT curve |
| D01 | 50% | 53%, 69% | the RT stages after it: seeds 0 and 1 start alike, one recovers |
| C04, top 100k | 34% | 36%, 42% | the RT stages after it |
| 200pg_rep1, koth | 86% | 89%, 83% | the mass bootstrap: 11 proteins against 50 and 53, mass sigma 1.43 ppm |
| B04, stable control | - | 52-53% | recovers every time, from 168-266 bootstrap proteins |

In the long runs the bootstrap does not separate bad from good: not the number of proteins or anchors, nor the share of likely right proteins.

## 2. Which random part (`q2_swaps.txt`, `q2_swaps_other.txt`, `q2_ransac.txt`)
| exchanged between a bad and a good seed | bad becomes good | good becomes bad |
|---|---|---|
| first RT curve only | 6 of 6 | 4 of 6 (not D01, C04) |
| decoys only | 2 of 3 | 1 of 3 |
| seed of the RT fit only | 3 of 6 | 1 of 6 |
| folds only | 0 of 3 | 0 of 3 |
| classifier seed only | 0 of 3 | 0 of 3 |

The rule was: both directions, in most runs. The first curve passes. No single seed does: decoys and RT seed draw the curve together. H2a and H2b failed as written.
Why the curve is short: RANSAC looks for a straight line and narrows its limit from 2.5 to 1.0, 0.5 and 0.3 min, but the true relation is bent, so one straight stretch survives.
Same anchors, 200 RT seeds: A05 seed 1 covers 22-57% (5th to 95th percentile), and 77% of the seeds give under 45%. Its good seed 0 was lucky: 93% of the RT seeds give under 45% there.
Without the narrowing 78-99% are covered, and the curve is closer to the reference in all 12 anchor sets of the first four runs. It is not always right:
in A05, E04 seed 2, C02 and C04 it is typically still 20-45 min off for the worst tenth of the anchors.

## 3. Can uno see it (`q3_choose.txt`, `q3_check.txt`, `q3_both.txt`)
Yes on long runs: **the most proteins found after any RT stage, before the classifier; under 334 = suspect.** uno already logs it. Chosen on 55 searches (18 of 18 found, no false alarm), then checked once:

| not used for the choice | bad, found | good, false alarms |
|---|---|---|
| PXD030780, no cut | 16 of 16 | 16 of 44 |
| PXD030780, top 100k | 0 bad | 0 of 60 |
| PXD028735, both tables | 0 bad | 0 of 30 |
| short files, both tables | 13 of 13 | 91 of 203 |

D02 without a cut (0 groups in all three seeds) is listed apart; all three are flagged. On short files the limit is useless.
Description after the check: if bad is measured against the best search of the run with OR without the cut, the number finds 32 of 33 bad searches with 3 false alarms in 30.
By that measure 33 of these 63 uncut searches (21 runs) are bad.
Caution: the number is close to the outcome itself. It says that a search went wrong, not why. The ratio to the final count separated the 55 searches equally well and was not checked.

## 4. Why the intensity cut makes it rarer (`q4_cut.txt`, `q4_cross.txt`)
Not by a longer first curve: over 200 RT seeds a short one is rarer in D01 only (24 to 7%), not in A05 (93 to 100%) or E04 (38 to 63%). H6 failed there.
It lets the search recover. The random match rate falls from 0.50-0.54 to 0.38-0.42, and 21-24% instead of 17-19% of the anchors lie on the true curve (medians).
Test: the top 100k search with the first curve of the collapsed uncut search ends at 2,305 (D01), 2,258 (A05) and 2,275 (E04) groups; the uncut search with that curve had 903, 128 and 173.
The curve still matters: the uncut searches with the curve of the top 100k search rise to 2,202, 1,237 (just under the line of 1,248) and 2,427.
The cut is no guarantee: C02 and C04 collapse with it.

## Still unknown
- Why the good search survives the bad curve in D01 and C04, and what decides recovery when two searches start alike.
- Whether the mass bootstrap is the usual first failure on short files: one run was looked at.
- Whether other gradients, columns or instruments bend the RT relation as much. All long runs here are PXD030780.
- What a better first curve does to the real error. Nothing here was judged by entrapment.

## Two proposals for a fix, neither built
1. **Narrow around a bent curve.** Keep the 2.5 min line as the start, then narrow around a monotone curve through its points instead of around a new straight line, and continue the ends with a slope instead of flat.
   Risks: it changes every search, good ones too. In the two good 200pg seeds the curve without narrowing is worse than today's (0.4 against 0.0-0.1 min median), and in A05, C02 and C04 it may not be enough.
2. **Notice and retry.** When few proteins remain after the RT stages, fit the first curve again with other RT seeds and keep the start with the most proteins.
   Risks: keeping the best of several favours lucky lists, so it needs an entrapment test; more time; the limit of 334 does not fit short files; in C04 another RT seed did not help.
Until then `--max-features 100000` is the available protection on long Orbitrap runs, with its known losses.
