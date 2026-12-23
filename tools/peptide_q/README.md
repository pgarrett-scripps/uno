Can uno give peptides a q-value? Read-only checks on archived IonStar single-run searches
(`~/Data/quant_core_20260929/search/seed0`, six files). Argument: a text file listing
`peptide_scores.tsv` paths. `within_proteins.py` also needs `matrix_diagnosis/extract.py ionstar`.

- `marginal.py`: target-decoy q-values over all peptides, checked against absent yeast.
- `within_proteins.py`: error rate of human peptides in 1% proteins from decoy scores,
  checked by how often their feature rises with the E. coli amount.
- `leave_one_out.py`: the same check with each protein judged without the peptide itself.

- `yardstick.py [cache]`: the yardstick with a noise control (rises minus falls, recentred),
  tested on planted wrong peptides, then the unchanged q-value again.

Result: no peptide q-value ships. Ordinary q-values accept nothing at 10%. The within-protein
q-value could not be validated. `within_proteins.py` and `leave_one_out.py` count every rise
as an error and so overstate the error rate; with the noise control a claimed 5% measures
13.0% (SE 1.5) on IonStar. That yardstick itself fails its planted test for high-scoring
peptides (known 100% wrong, measured 119%, SE 6), and it is unusable on PXD007683, where
more rows fall than rise.
