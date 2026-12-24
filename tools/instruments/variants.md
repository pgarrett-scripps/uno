# Six variants, fixed 2026-12-24 before any of them ran

Chosen from results/diagnosis_*.txt only (MS2-identified peptides among koth's features, no uno search).
Seed 0, development files: TTOF6600 A and B Alpha_01, Synapt XS A Beta_01. Features from koth 0.12.0 with
uno's bundled config; the cut is made on koth's feature table, which uno reads with --features. "Top N":
the N most intense features of the run by apex intensity, counted before the other cuts.

| | picker | cut | uno tolerance |
|---|---|---|---|
| k50 | koth's own fit on profile data | charge 2+, 3+ scans, top 50,000 | 10 ppm |
| k100 | the same | top 100,000 | 10 ppm |
| k200 | the same | top 200,000 | 10 ppm |
| local100 | highest sample (converter default) | as k100 | 10 ppm |
| iso3 | koth's own fit | charge 2+, 3+ scans, 3+ isotopes, no intensity cut | 10 ppm |
| ~~wide~~ | koth's own fit | the best of k50, k100, k200 per instrument: dropped, never run, see below | 15 ppm |

k50-k200: how much noise uno tolerates. local100 against k100: what the picker is worth. iso3: the best that
uno's and koth's present settings can do without an intensity cut. wide: SCIEX is 4.7 ppm off, so the 10 ppm
window cuts one side. "Best" and the choice of a profile: most protein groups at uno's own 1% with the
estimated error at most 1.5%. Gaussian and segment pickers are left out: koth's fit is as good here.

## The sixth variant is `offset`, not `wide`: CHANGED AFTER SEEING RESULTS (2026-12-24, agreed with the lead)

`wide` could not run: "best" needs an estimated error of at most 1.5%, which no variant reached (SCIEX A had no
proteins at all). Cause seen on SCIEX A: uno's calibration settles between -0.13 and +0.44 ppm while the
MS2-identified peptides are at -4.7 ppm.

`offset`: as k100, on all three development files, with the masses of each file corrected by the offset read
from that file's own MS1. Rule (offset.py): take the features of the k100 cut; histogram, in 1 ppm bins from
-40 to +40, their distances to all target peptide masses of the search FASTA; subtract a quadratic fitted
outside +-15 ppm; within +-15 ppm take the highest 5-bin mean; the offset is the excess-weighted mean of the
bins within 6 ppm of it. No decoys, RT, scores or MS2.
Known when this was written: the MS2 value of SCIEX A, and the rule's output there (-5.4) and on Synapt A (0.0).
Not known: SCIEX B and the Orbitrap control, which should be near 0. A ceiling run with the MS2 value is needed
only if the estimate for SCIEX A misses -4.7 by more than 1 ppm; it does not.
