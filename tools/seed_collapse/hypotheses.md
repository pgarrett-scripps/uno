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
