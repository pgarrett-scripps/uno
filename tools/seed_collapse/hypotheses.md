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
