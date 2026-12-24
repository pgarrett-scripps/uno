# Does an intensity cut before the search help uno on Orbitrap runs? Arms, fixed before the development round

Design and marks: the lead's note 2026-12-24-feature-cut-orbitrap.md, with four changes agreed before any run.
Found by accident as a control (PXD028735 Orbitrap A Alpha_01, seed 0): 1,250 groups without and 1,621 with a
top 100k cut. The 1,250 read the run by --raw, the 1,621 a koth table by --features, so two things differed.

| arm | features kept |
|---|---|
| base | all |
| clean | charge 2+, 3+ scans |
| t200, t100, t50 | clean, and among the 200,000 / 100,000 / 50,000 most intense of the run |
| r25 | clean, and among the 25% most intense of the run |

Every arm, base included, reads the same koth 0.12.0 table by --features; arms differ in rows only (cut.py).
Intensity is intensityApex, ranked over all features before the other conditions. uno and FASTA as in the
SCIEX held-out check, bundled settings, r = 0.4813.

Gate, before the round: base by table on A Alpha_01 seed 0. t100 (1,621) must be at least 10% above it, so base at
most 1,473. If not, stop: the gain is not shown to be the cut, and --raw against the table is looked at instead.
Development: B Alpha_01, A/B Beta_01, A/B Gamma_01, seeds 0-2, 90 searches. A Alpha_01 is shown, never counted.
A/B Beta_02 are left out because their uncut results were already seen.
Choice: per run the median over seeds of the ratio to base in depth at 5% (Arabidopsis walked up the list); largest
median over runs among arms with a pooled own-1% estimate of at most 1.5%. Within 2%, t100 wins: r25 is about 107,000
features here, so these runs cannot separate the two, and on short runs r25 would remove most features.
Go on only with a median of at least 1.10 and all five runs above 1. Arabidopsis counts at the 5% point are printed.
Check, not an arm: base by --raw against base by table where the --raw searches exist.
