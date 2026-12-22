Can uno give peptides a q-value? Read-only checks on archived IonStar single-run searches
(`~/Data/quant_core_20260929/search/seed0`, six files). Argument: a text file listing
`peptide_scores.tsv` paths. `within_proteins.py` also needs `matrix_diagnosis/extract.py ionstar`.

- `marginal.py`: target-decoy q-values over all peptides, checked against absent yeast.
- `within_proteins.py`: error rate of human peptides in 1% proteins from decoy scores,
  checked by how often their feature rises with the E. coli amount.
- `leave_one_out.py`: the same check with each protein judged without the peptide itself.

Result: ordinary q-values accept nothing at 10%. Within 1% proteins a claimed 5% measures
16% wrong, and 14% with the leave-one-out proteins, so neither is a usable q-value.
