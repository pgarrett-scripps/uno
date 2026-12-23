# Significance tests on ratio abundances (offline, development data)

`moderated_tests.py`: Welch, limma's moderated t, DEqMS, a test that adds the disagreement
between a protein's peptides, and limma's treat. Running it checks them on simulated data.
`evaluate.py`: the comparison. Its rules were committed (67b88a3) before any species result.
Result: `results/report_b.txt` (2026-12-23).

In short, on IonStar and PXD007683 every alternative ranks proteins better than Welch: at the
same number of true calls the human share falls from 3.2% to 0.2-0.5%, lower in 5 of 6 files
(in the sixth it was already 0). The moderated t and DEqMS alone also call more, and at a
nominal 5% their human share is higher than Welch's (IonStar 5-7%, PXD007683 11-22%). With a
tested minimum change of 1.2-fold the moderated t has 0.5% human calls and 6% fewer true
calls. The six files are three search seeds of two experiments, not six experiments, and no
true ratio in them is below 1.2.

On PXD028735, 12 v 12, 90-94% of the human calls are changes under 1.2-fold (median 1.07 to
1.08). Averaging the four injections of each preparation lowers the human share from 34-38%
to 15-17%; testing for a 1.2-fold change lowers it to 1-2%.
Real changes under 1.2-fold are lost by design: treat asks whether a change is larger than
1.2-fold, so a true 1.1-fold change is not reported however many runs support it.

Frozen candidate (2026-12-23): moderated t with treat at 1.2-fold, on ratio abundance, with the
injections of one preparation averaged. No other fold change or prior from here on.
Nothing here ships without a frozen test on a dataset uno never used.
