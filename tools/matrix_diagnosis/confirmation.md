# Confirmation of ratio abundance on PXD028735 (approved by the lead 2026-12-22, before any run)

Dataset: Orbitrap DDA arm, Q Exactive HF-X, 24 runs, 150 min. Conditions A and B, three
samples each (Alpha, Beta, Gamma), four injections per sample. Human is constant; A over B
is 2-fold for yeast and 1/4 for E. coli, so proteins change in both directions.

Frozen:
- features, alignment and search: the archived study binaries and configuration
  (koth_ff c2ca3529, koth_align 4bf94d7c, detection.toml, alignment.toml, search.toml,
  summed cell intensities), as used for IonStar and PXD007683
- the 24 archived mzML files and the pinned three-species FASTA
- uno: branch feat/ratio-abundance; `sum` against `ratio`, both changes together, no
  option changed. Search seeds 0, 1, 2. Binary 62a9013f (commit 5bbc303), recorded before
  the first search; on IonStar and PXD007683 its `sum` output is byte-identical to `next`
  and to the archive, and its `ratio` output equals the Python version (8e-6 log2)
- test: the archived one (log2, Welch, BH at 5%, at least two peptides, values in at
  least 3 of 4 runs per side; the median offset for `sum`, none added for `ratio`)

Primary: three contrasts of 4 v 4 runs (A v B within Alpha, Beta, Gamma), pooled. Each
seed is judged; the median seed decides. All must hold:
 1. human calls / all calls lower than with `sum`; 95% interval of the ratio of the two
    proportions, resampling protein groups, below 1
 2. true calls (yeast up, E. coli down) at least 0.95 times `sum`
 3. median absolute log2 error of yeast and E. coli groups at most 0.05 above `sum`
INCONCLUSIVE, not a pass, if `sum` gives fewer than 20 human calls over the three pooled
contrasts in the median seed (rule added by the lead before any run).
A seed passes if all three marks hold; the verdict is the one shared by two of three seeds.
Runs that the shared features cannot link to a group's largest linked set are missing.
Reported, not judged: 12 v 12, each species, each contrast, each seed, the absolute human
share (a lower bound on the false discovery proportion), groups without a value.
Species: groups whose members are all from one species; mixed groups are left out.
Input check, added 2026-12-23 before extraction: check_mzml.py must find no damaged spectrum in
any of the 24 mzML files (empty, m/z out of order, unreadable, or intensity above 1e13). Any hit
stops the run.
One run. No other rollup, offset or threshold afterwards.

Prior use:
- uno: no mention in any uno, uno-paper or uno-lfq-paper commit. In their working files,
  the name occurs only in two copied koth documents and one third-party package. No
  uno-format output under the dataset's folder. The same searches find IonStar and
  PXD007683. Shell history and old session transcripts hold too little to use as evidence.
- koth: yes. koth-lfq-paper's confirmation cohort; koth 0.10.0 then changed its cell
  estimator from sum to apex citing it. The frozen koth binaries and configuration date
  from 2026-09-16, before the 24 files were downloaded (2026-09-21), and keep the sum.
Scope: independent of the two changes under test and of the frozen pipeline. Not an unseen
dataset for the group: its koth results are known.

## Result (2026-12-23): PASS, 3 of 3 seeds

Pooled over the three contrasts, `sum` to `ratio`, seeds 0 / 1 / 2:
- human share of calls: 42.2 -> 7.8%, 42.0 -> 10.6%, 40.9 -> 11.0%; ratio of shares x0.19, x0.25, x0.27
  (upper 95% ends 0.23, 0.31, 0.32)
- true calls: 895 -> 998, 953 -> 1096, 982 -> 1131
- median absolute log2 error: 0.423 -> 0.202, 0.426 -> 0.203, 0.397 -> 0.190
Not better: E. coli true calls fall slightly (155 -> 150, 171 -> 164, 178 -> 174) and its error
rises in seed 1 (0.867 -> 1.009). The human share stays above the nominal 5%, and in 12 v 12
(reported, not judged) it is still 34-38%. koth had used this dataset before (see above).
Full table: results/confirmation_PXD028735.txt.
