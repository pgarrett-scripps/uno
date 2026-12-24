# isotope_score as the feature cutoff, fixed before any of its searches

Design: the lead's note 2026-12-24-isotope-score-cut.md, with its last section (changes agreed before any search).
Nothing is submitted before the PXD030780 verdict of t100 is in and the lead has checked it.

Runs: B Alpha_01, A/B Beta_01, A/B Gamma_01, seeds 0-2; tables, uno binary, FASTA, settings and search command as in
arms.md. base and t100 are reused. 3 arms x 5 x 3 = 45 searches. Every arm has charge 2+ and 3+ scans.

| arm | features kept |
|---|---|
| isoX | isotope_score at least X |
| both100 | best by the sum of the two ranks (intensity, isotope_score), as many as t100 keeps in that run |
| t200isoX | among the 200,000 most intense of the run (counted as in t100), and isotope_score at least X |

X = 0.87: the value (2 decimals) at which the median run keeps closest to the 90,413 features t100 keeps in the median
run (92,707). Ranks of both100 are among the features that pass charge and scans; ties by intensity. Ranking before
those conditions was dropped: a third of the 100,000 best isotope scores are charge 1+, so the list was shorter than
t100's. An arm with the 100,000 best by isotope_score alone was dropped: nearly the same list as isoX on these runs.
Features kept: isotope_counts.txt.

Marks, ratio to t100 in the same seed, per run the median over seeds:
- Better: own-1% median at least 1.05, depth at 5% median at least 1.00, at least 4 of 5 runs above 1 in own 1%,
  pooled own-1% estimate (median seed) at most 1.5%. Best by own 1% if several.
- As good and automatic, isoX only: own 1% and depth at 5% medians at least 0.97, estimate at most 1.5%, and the short
  runs pass: 18 files, koth input, base reused, 54 searches, only if the first part holds. Median isoX / base over the
  18 files at least 0.98 at 5% and at 2%; no load group under 0.95 at 5%. Group values at 2% are printed without a
  mark: a group is 3 Astral or 6 DirectMS1 files, and base against base with the next seed already gives 0.913 there.
- Neither: closed. No other X, score or number is tried.
These runs also chose t100, so a pass is development only; a claim needs a data set not used so far, with Ty's yes.
Seen before: every base and t100 result of these runs and of the short runs. No search of the three arms.
