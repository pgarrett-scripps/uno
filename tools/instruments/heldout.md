# Held-out check of the SCIEX profile `offset`

Written before any held-out file was converted. Design and marks: the lead's note 2026-12-24-new-instruments.md
and the two additions agreed before the development searches (minimum list, estimator).

Files: TTOF6600 A and B, Beta_01, Beta_02, Gamma_01 (PXD028735); seeds 0, 1, 2. Profile `offset` exactly as in
variants.md. Reference: the Orbitrap runs of the same samples, bundled profile, same FASTA, uno binary and seed.

Per seed: E = pooled Arabidopsis estimate of the six own-1% lists, ARATH groups x (1 + 1/r) / all target groups,
r = 0.4813; S = median over the six files of SCIEX groups / groups of the matching Orbitrap run.
Judged on the median of the three seeds, for E and for S separately, and for the size of the six lists together:
- INCONCLUSIVE if the six lists hold fewer than 400 target groups
- WORKS if E is at most 1.5% and S at least 25%
- VALID BUT WEAK if only E passes; NOT SUPPORTED if E is above 1.5%
The point estimate decides; exact binomial intervals are printed. Known before: development gave 1.50% (0.65-2.94),
so E can fail by chance. One run, one judgement, nothing retuned after.
Also reported: offset, shares and A/B directions per file and seed, and the bundled profile's result on SCIEX,
0 proteins on the development file searched; it is not run on the held-out files.

Raw files must match the SHA-256 list of the download. A damaged or empty spectrum, a spectrum
that is not MS1, or a wrong count stops the run before any search and is reported first.
Synapt B_Beta_01 stays unopened.
