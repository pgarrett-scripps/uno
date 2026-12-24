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
| wide | koth's own fit | the best of k50, k100, k200 per instrument | 15 ppm |

k50-k200: how much noise uno tolerates. local100 against k100: what the picker is worth. iso3: the best that
uno's and koth's present settings can do without an intensity cut. wide: SCIEX is 4.7 ppm off, so the 10 ppm
window cuts one side. "Best" and the choice of a profile: most protein groups at uno's own 1% with the
estimated error at most 1.5%. Gaussian and segment pickers are left out: koth's fit is as good here.

## Seventh variant, SCIEX only: ADDED AFTER SEEING RESULTS (2026-12-24, approved by the lead)

SCIEX A gave 0 proteins in k50, k100, k200, local100 and iso3. uno's calibration settled between -0.13 and
+0.44 ppm; the MS2-identified peptides of that file are at -4.7 ppm.
- offMS2_k50, offMS2_k100 (ceiling, never a candidate): k50 and k100 on A with the known -4.7 ppm removed.
- Only if that finds proteins: the offset estimated from each file's own MS1. Only this may be frozen.
