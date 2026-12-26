# Why single searches collapse by seed: hypotheses, each written before its test

Task: agent-teams/projects/uno/notes/2026-12-26-seed-collapse.md. Diagnosis only. Bad = own-1% groups under half of the
best seed of the same run and table. Bad here: D01 seed 0, A05 seeds 1 and 2, E04 seed 2. Good: D01 1, 2; A05 0; E04 0, 1; B04 0-2.

Seen before this file was written: the logs of those 12 searches (and the group counts of all runs, from the brief and stage 1
of the automatic cut). Logs of no other PXD030780 search have been compared for this question.

Where a search uses the seed (code, 5235e18):
1. decoys (digest.decoy_seed): the shuffled sequences, and through them p, the first decoy in each protein list, every q
2. rt (scoring.rt_seed): which anchor pairs RANSAC draws for the first RT curve; nothing else
3. cv (scoring.cv_seed): the three folds of the classifier
4. classifier (scoring.classifier_seed): row and column sampling of the trees
The RT model itself is fixed: uno does not train it on the run (`ondata_rt` is a dead key).

H0  The same seed twice, with another number of threads, gives the same file. If not, threading is a cause too.
H1  The first stage where bad differs from good is the first RT curve (RANSAC on the anchors), not the mass bootstrap before it.
    From the logs: A05 has 100 / 107 / 139 bootstrap proteins and 5,653 / 5,830 / 6,857 anchors, but 94 / 57 / 88 anchors on the curve
    and 1,222 / 0 / 235 proteins after the first RT stages.
    Test: distance of the first curve from the run's reference curve (last stage of its best search), median over the anchors' predicted
    RT. H1 holds if each bad search is further off than every good search of the same run, while bootstrap size, mass shift, mass sigma
    and the share of anchor proteins that are in the best list do not order that way. If the anchors already do, the bootstrap is first.

## After question 1 (q1_stages.txt, q1_first_curve.txt), before any search of question 2

H0 holds: 17 of 17 searches byte-identical to the finished ones (4 with the old binary and 4 instead of 8 threads, 12 with debug output, 1 with it off).
H1 as written holds in E04 and in A05 (median distance: bad 5.30 against 0.98 and 2.22; bad 14.15 and 2.95 against 2.03), and FAILS in D01
(bad 1.72 against 1.73 and 2.02): D01 seeds 0 and 1 start from equally short curves and part only in the RT stages that follow.
Bootstrap size, anchor count and the share of likely right anchor proteins do not order bad and good in any of the three runs.
What the bad curves have in common, seen in the data: they end early (covered: 19, 34, 35 and 50% of the anchors; good 52-75%), and uno's curve is flat after its last knot.

Pairs (bad, good): D01 (0, 2), A05 (1, 0), E04 (2, 0). Flip = the search changes side of the line 'half of the best seed of that run' (1,313; 1,248; 1,302).
A part is a cause if it flips bad to good AND good to bad in at least two of the three runs.
H2a rt seed: a cause. H2b decoys: a cause, because they decide which proteins and so which anchors enter. H2c cv and classifier seeds: no flip in any run;
    by the code they act only after the RT stages.
H3  The curve itself is enough: with the first curve of the good search the bad one becomes good, and the reverse, everything else unchanged (UNO_DIAG_CAL), in all three.
H4  Mechanism: RANSAC looks for a STRAIGHT line, with the limit narrowed from 2.5 to 1.0, 0.5 and 0.3 min, but the true relation is bent. Only one straight stretch
    survives, and chance decides which. Test without searches, on the saved anchors: the same code with 200 rt seeds per anchor set. H4 holds if the covered
    share varies widely for one and the same anchor set, and if 2.5 min alone (no narrowing) covers more.

## After the 30 swaps (q2_swaps.txt) and the 200-seed test (q2_ransac.txt), before any search or log of the parts below

H2a (rt seed) and H2b (decoys) FAIL as written: each flips both ways in one run only (rt in A05, decoys in D01). H2c holds: folds and classifier flip nothing in 12 searches.
H3 fails as written (all three), but the first curve passes the rule for a cause: bad to good in 3 of 3, good to bad in 2 of 3 (D01 falls from 2,625 to 1,947, not under the line).
So the first curve is the cause, and decoys and rt seed produce it together: the decoys set which anchors enter, the rt seed which stretch RANSAC keeps.
H4 holds for the narrowing (same anchors, 200 rt seeds: covered 21-57% in A05; without narrowing 78-99%), but the longer curve is not always right: in A05 and E04 seed 2
it is still more than 20 min off for a tenth of the anchors. The anchors themselves are a second part there.

H5  C02 and C04 (top 100k) and koth 200pg_rep1: the same stage breaks, i.e. in each run the bad seeds have the shorter first curve, and exchanging the first curve flips both ways.
    Pairs: the worst and the best seed of each. Also the rt seed both ways (a decoy swap is the same pair of decoys and rt seed as the reverse rt swap, so it is left out). 12 searches.
    200pg_rep1 has another protein count and gradient; there H5 may fail.
H6  Question 4: the cut removes weak features, which match by chance. So p falls, more proteins pass the mass bootstrap, a larger share of the anchors lies on the true RT curve,
    and RANSAC then keeps a longer stretch. Test: debug searches of D01, A05, E04 with the top 100k table, seeds 0-2 (9 searches), and the 200-seed test on their anchors.
    H6 holds if p is lower, the on-curve share higher and 'early' (under 45% covered) rarer in all three runs. If only some of these move, say which.
Q3  Warning number. Candidates, all from the log of a finished search and fixed now:
    a RANSAC inliers; b inliers / anchors; c most proteins after any RT stage ('candidate .. confident'); d bootstrap proteins; e conf_mean - DECOY_mean of the classifier, best candidate;
    f training peptides ('conf='), largest; g evidence-retention or broad recovery was needed; h c / final proteins.
    Chosen on the searches of questions 1 and 2 (no cut and top 100k, not 200pg): the candidate with the best balanced accuracy, threshold in the middle of the gap or at the best split.
    Then ONE check on the finished searches not used here: PXD030780 without a cut (21 other runs), with top 100k (20 other runs), the five PXD028735 runs (base, t100) and the short files.
    Bad = under half of the best seed of that run and table. Reported: hits, misses, false alarms per set. A run in which every seed fails cannot be seen as bad by this rule: listed apart.

## After question 4's nine searches (q4_cut.txt, q4_first_curve.txt)

H6 FAILS as written. p is lower and the on-curve share of the anchors higher in all three runs, but the short first curve is rarer in D01 only (24 to 7% of 200 rt seeds;
A05 93 to 100%, E04 38 to 63%). (cut.py first printed 'early' from the wrong column, all 0%; corrected before this was written, the 200-seed table was right.)
In A05 the three searches with the cut start from curves of 35-39% and still end at 2,392-2,437 groups; without the cut 34% and 19% ended at 1,047 and 128.
H7  The cut does not prevent the short first curve, it lets the search recover from it: with fewer random matches more proteins pass in the part of the gradient that the curve covers,
    and the next stages extend the curve from them. Test: the top 100k search with the first curve of the collapsed search without the cut (D01 seed 0, A05 seed 1, E04 seed 2).
    H7 holds if it stays above half of the run's best top 100k seed in at least two of three. Also run, without a prediction: the collapsed search without the cut, with the
    first curve of the top 100k search of the same seed. 6 searches.

## Outcome of the rest (report.md)
H5 holds in C02 only: C04's bad and good first curves are nearly equal (34 and 36%), 200pg fails one stage earlier. The curve swap flips bad to good in 3 of 3, good to bad in 2 of 3.
H7 holds in 3 of 3 (2,305, 2,258 and 2,275 groups).
