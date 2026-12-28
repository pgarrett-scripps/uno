# Changelog

## Unreleased

- `scoring.rt_curve_bend` (default false), experimental: narrow the first RT curve around its
  own bent shape instead of around straight lines, and continue its ends with a slope. Aimed
  at long runs in which single seeds find far fewer proteins than others.
- `--max-features N` (`matching.max_features`), off by default: search only features that
  are among the N most intense of the run and have charge 2 or more and at least 3 scans.
  For long Orbitrap runs, with N = 100000; it can cost proteins on other runs. uno prints
  the features before and after and records them in the run manifest. Works with
  `--features` and `--raw`. Measurements and limits: `docs/max-features.md`.
- `scoring.consensus_passes` (default 1, off): run the scoring stage several
  times on the same features, decoys, matches and RT predictions, changing only
  the RT-fit, cross-validation and classifier seeds, and report one protein list
  from the mean binomial scores with target-decoy pair competition and the usual
  q-value. The run manifest lists each pass. With 1 the output is unchanged.
- **Changed default:** `--out-abundance` now writes ratio-based abundances (median
  pairwise peptide ratios between runs, aligned on the most common level across
  proteins) instead of summed intensities. Every number in the table changes: the values
  are normalized across runs and cannot be compared with those of 0.1.0.
  `--abundance-method sum` gives the previous values exactly. Protein, peptide and
  precursor tables are unchanged. `ratio` lowers false changes but does not control them;
  see the test in `docs/matrix-input.md`.
- uno prints the abundance method on every search that writes abundances and records it in
  the run manifest. Ratios need two runs: without `--abundance-method`, one run gets sums
  with a warning (once for a whole `--matrix-batch-out`); `--abundance-method ratio` on one
  run is an error.
- Documentation: `--out-peptides` also works for `--features` and `--raw`, as it did in
  0.1.0; it was described as matrix-only. The help and README now say that it lists every
  candidate peptide, without a score or q-value. The table is unchanged.
- LightGBM is now an optional cargo feature, `lightgbm`, off by default. The
  default build links no prebuilt library and gives unchanged results. Setting
  `UNO_ML_LIGHTGBM` in a build without the feature is an error, where it would
  otherwise be ignored.
- `mean_rt_diff` in the protein table now holds its real value, the mean absolute
  difference in minutes between observed and predicted retention time over the
  protein's observed peptides. It was always 0.000. No other column changes.
- The protein ensemble and classifier settings are now configurable:
  `scoring.ensemble_bands` (40), `scoring.ensemble_bands_used` (14) and
  `scoring.min_child_weight` (80). The defaults are the values uno already used.
- Warn about config keys that have no effect: eleven in `[scoring]`
  (`calibration_fdr`, `bootstrap_rounds`, `iterations`, `max_train_rows`,
  `seed_min_runs_frac`, `discriminant`, `ondata_rt`, `ondata_rt_lambda`,
  `ondata_rt_finetune`, `mass_anchor`, `rt_calibrated`) and the whole `[protein]`
  section. They are still accepted in this release.
- Remove 40 undocumented `UNO_*` environment variables that switched on
  experiments rejected during development, and the code only they reached. The
  default search is unchanged. uno now warns when a `UNO_*` variable it does not
  read is set. Still read: `UNO_RT_CACHE`, `UNO_RT_CACHE_DIR`, `UNO_IM_CACHE`,
  `UNO_IM_CACHE_DIR` and `UNO_ML_LIGHTGBM`.
- Every search now writes a run manifest beside its first output file
  (`proteins.tsv` -> `proteins.tsv.manifest.json`; `run.manifest.json` in a
  `--matrix-batch-out` directory). It records the uno version, command line,
  resolved seeds, the configuration the search used (command-line seed and
  Bruker defaults applied, plus koth's settings for `--raw`), every `UNO_*`
  environment variable that was set, and the path, size and SHA-256 of each
  input. Existing output files are unchanged.
- Fix RT prediction cache corruption under concurrent searches. Every run used
  to append its rows to one shared `<fingerprint>.tsv`; two searches running at
  once interleaved mid-line, and the loader accepted the torn rows, so later
  searches scored against wrong RT predictions (measured: protein depth at a 1%
  entrapment ratio moved from 822 to 1026 on one benchmark acquisition). Each
  write now publishes an immutable shard, written to a temporary file in the
  cache directory and renamed into place only once complete, as the IM cache
  already did. Rows are validated on load (a peptide sequence and a finite
  number, nothing else), so a damaged shard costs cache hits instead of changing
  a result, and the cache path carries a format segment (`tsv-v2`) so the old
  single-file layout is never read. Cache-cold and cache-warm searches are
  byte-identical to each other and to the published outputs.

## [0.1.0] - 2026-10-11

First public release, on crates.io as `uno-ms` (command `uno`).

- Build on the published koth-ms crate (0.12.0) instead of a sibling `koth_ff`
  checkout. Thermo `.raw` input now uses koth-ms's pure-Rust reader, needs no
  .NET runtime, and is on by default (`--no-default-features` drops it).
- Packages renamed for crates.io: `uno` -> `uno-ms` (binary still `uno`),
  `uno-core` -> `uno-ms-core`, `uno-lightgbm-sys` -> `uno-ms-lightgbm-sys`,
  `uno-rt-train` -> `uno-ms-rt-train` (not published; binary still
  `uno-rt-train`). Library names are unchanged (`uno_core`, `uno_lightgbm_sys`).
- sequoia-boost comes from crates.io (0.2); no sibling checkouts are needed
  to build.
- Digestion no longer depends on `sage-core`: `uno_core::digest` ports Sage's
  database builder (FASTA parsing, enzymatic cleavage, static and variable
  modifications, reversed decoys). On two entrapment FASTAs and six digest
  configurations the peptide database is identical to the sage-core build.
- The bundled RT and IM CNN weights moved into `crates/uno-core/models/`
  (symlinked from `models/`) so they ship inside the crate.
- The `uno` binary finds the vendored LightGBM library through the sys crate's
  `links` metadata, so the rpath is correct for crates.io builds.
- Release metadata: CITATION.cff, .zenodo.json, CI, and a release workflow that
  publishes the crates when a GitHub release is published.

## Pre-release development history

### Unreleased — KOTH 0.7.0 compatibility

- Require the sibling KOTH dependency at version 0.7.0 and record the released source revision. Pin additive isotope-evidence defaults in both raw profiles and update the standalone feature configuration.
- Accept long-bundle schemas 2/3 alongside legacy schema 1, validate group confidence and exclusive-signal provenance, and retain suppressed-cell zeros. New group admission replaces the removed seed floor; original anchor-quality checks remain.
- Add the current LFQ configuration using `max_group_qvalue = 0.05`. The approved publication rerun is 23 extractions, two alignments and 75 searches; current manuscript results remain the archived 0.6.0 evidence until rerun.

### Unreleased — experimental RT-first IM sequence CNN

- Added charge-aware IM training and fine-tuning using the shared RT sequence CNN, with Rust inspection, prediction, and independent evaluation.
- The bundled IM CNN supplies a default soft classifier feature (`--no-im` disables it; `--im-model` overrides it) after RT/mass shortlisting; there is no IM cutoff. Incompatible legacy feature schemas are rejected.
- IM search precomputes the target/decoy library at observed IM charges and caches raw predictions across runs and calibration attempts, keyed by model, sequence, and charge. `UNO_IM_CACHE_DIR` sets storage; `UNO_IM_CACHE=0` disables caching. Shortlist calibration remains run-specific.
- IM caches now use Zstd-compressed Parquet chunks in reusable, per-user OS temporary storage. `UNO_IM_CACHE_DIR` can select persistent storage. Atomic publication keeps incomplete writes invisible; old TSV caches remain untouched.
- A 27-search trial improved six of nine CNN/off pairs, lost two, and tied one. Median depth increased in all three acquisitions, but the predefined consistency rule was not met; the default promotion retains this limitation.

### Unreleased — top_k throttle fix + ms1searchpy-comparable peptide metric

Head-to-head on ms1searchpy's exact single-run input (koth HeLa `.features.tsv`,
same target FASTA, matched digest: mc=0, len 7–30, no variable mods, 10 ppm,
shuffled decoys) showed uno at protein parity (149 vs 155) but reporting far
fewer "peptides" — a metric artifact plus a candidate-depth throttle.

- **`top_k` default 25 → 50.** The per-feature candidate cap was silently
  dropping real peptides before RT could rescue them. Human+yeast entrapment on
  the single-run HeLa data: 25→105 IDs, 50→208, 100→275, all at ~1% entrapment
  FDP. Raising it ≈2× the honest IDs at negligible cost. This also overturns the
  previously-recorded "~218 single-run ceiling" — that ceiling was the throttle,
  not the data.
- **Matched-peptides metric** (`--out-matched-peptides`, always logged): distinct
  target peptides mapping to a confident (q≤1%) protein with ANY feature inside
  3σ mass + 3σ RT — ms1searchpy's "Matched peptides for top-scored proteins".
  Lets the two tools be compared on the same (lenient, non-peptide-FDR) number
  instead of uno's stricter 1%-peptide-FDR count. On the matched input uno now
  reports 268 proteins / 2631 matched peptides vs ms1searchpy 155 / 1700.
- RT model (pure-Rust CNN vs feeding ms1searchpy's own DeepLC predictions) makes
  no material difference to the result; the throttle was the lever.

### Unreleased — DirectMS1 single-run + mass-anchor rewrite (major)

uno was ~20x behind ms1searchpy on single runs and weak on aligned matrices (62
proteins on koth human+E.coli). Root cause: decoys were mass-twins (interior
permuted in place → same mass), inflating the random-match rate 4x and breaking
both the bootstrap and FDR. Reworked the scoring around ms1searchpy's algorithm,
now the DEFAULT:

- **Per-protein-pool shuffled decoys** (`decoy_shuffle`, default on): different
  mass per decoy → honest random-match null. Deterministic (sorted dealing).
- **Mass-anchor identifier** (`mass_anchor`, default on): iterative size-adjusted
  binomial bootstrap (mass stage at >=3 isotopes), then a **min-combined-deviation
  any-feature** pass — each peptide scored by the feature minimizing
  `mass_z² + (rt_diff/rt_sig)²`, a deviation-cutoff scan, and a target/decoy FDR.
- **Two-stage RT with histogram-peak (mode) calibration**: recalibrate RT on the
  deviation-confident peptides using a per-bin MODE fit (`Calibration::fit_robust`).
  The confident proteins' peptide sets are real-RT-diagonal + random-RT background;
  the mode tracks the diagonal where a median PWL is pulled off it (~5 min → toward
  DeepLC's true ~1-2 min), recovering each protein's lower-confidence peptides.
- **PAVA isotonic monotonicity** in `fit_robust`: the monotone constraint on the mode
  knots was a running-max upper envelope, which biases the curve UP at every noisy
  dip. Replaced with pool-adjacent-violators isotonic regression (least-squares
  monotone fit). Single-run 806 → 847 honest, aligned 469 → 604.
- **Greedy parsimony + target/decoy pair deletion** in the mass-anchor protein
  scoring (ms1searchpy `final_iteration`): each peptide is assigned to one protein
  and removed from competitors before rescoring, and the higher-scoring of each
  target/decoy accession pair is kept. Counting every shared/homologous peptide for
  every protein inflated spurious proteins and made the FDR optimistic. Tightens the
  entrapment-validated true FDR (3.6% → 3.0% at q≤0.01).
- A CV PFM rescorer (ms1searchpy `-ml 1`) is implemented (`ml_rescore`, OFF by
  default), using the fast closed-form CV-LDA (the `gbdt` crate is minutes/run and
  separates no better). On the current koth-derived input the mass+RT-gated candidate
  set is ~50/50 target/decoy and decoys (shuffled) share the targets' composition, so
  no classifier beats the min-deviation score at honest FDR — the lever is a purer
  gate (tighter RT), not the classifier. Adds amino-acid composition + `id_count`
  (the features ms1searchpy's ML uses) for when the gate is purified.
- `top_k` default 5 → 25.

**FDR honesty note:** the entrapment must use an RT library covering the entrapment
(yeast) peptides; otherwise they lack RT, are dropped from the deviation stage, and
"0 yeast" is guaranteed rather than earned. With full coverage, uno's target/decoy
q≤0.01 corresponds to ~3% true FDR; at a true 1% FDR uno identifies ~600 single-run
proteins vs ms1searchpy's 1510 (which is genuinely honest, 0 yeast). The remaining
gap is upstream feature richness + decoy coincidence, not the protein scoring.

Result (koth human+E.coli, 1% FDR, **entrapment-validated honest**, deterministic):
single-run **66 → 847** (vs ms1searchpy 1510); aligned **62 → 604**. The mass stage
reaches ms1searchpy parity (226 vs 204). Remaining ~1.8x to SOTA is the RT-recovery
multiplier. (An on-data MLP-readout fine-tune was tried in the mass-anchor stage and
did NOT help — the robust calibration already captures the run-level RT shift and a
129-d readout refit overfits the confident subset; left out.)

### Unreleased

#### Added
- ~~**On-data RT fine-tuning** (`scoring.ondata_rt_finetune`, on by default). Freezes
  the distilled MLP's penultimate embedding and refits only its linear readout on
  the run's confident hits (ridge, closed-form, deterministic). Keeps the pretrained
  representation — unlike the from-scratch composition ridge, which degrades depth —
  and is FDR-honest under two-proteome entrapment (0 entrapment false positives).
  +51% protein depth on the koth human+E. coli benchmark (39 → 59). Falls back to
  the frozen RT path automatically when the RT model exposes no embedding (gbdt).~~
  **REMOVED in `a91c6a9` (discriminant-path purge).** The implementation no longer
  exists; `scoring.ondata_rt*` are inert config keys pending removal from the
  struct. See `crates/uno-core/src/score.rs` ("was tried here … not a validated win
  anywhere"). The +51% figure was measured on the earlier development configuration
  and is retired to the manuscript's Supporting Information.

#### Performance
- Protein inference reworked: parallel threshold-optimization grid (rayon),
  memoized binomial tail, and best-first greedy parsimony with lazy invalidation.
  Protein phase ~40 s → ~1 s single-threaded (~40× algorithmic); full search
  43 s → 3.4 s (~13×). **Output byte-identical** to the prior implementation.
- Release profile: thin LTO + single codegen unit.

#### Docs
- Paper ported to Typst (`paper/paper.typ`, arkheion template); adds RT-fine-tune
  and performance results.

### 0.1.0 (unreleased) — initial MS1-only search engine

A complete DirectMS1-style MS1-only protein identification pipeline in Rust,
consuming a single-run biosaur2 feature file (the same input ms1searchpy uses).

#### Pipeline (crates/uno-core)
- **input** — reads a single-run biosaur2 `*.features.tsv` into a `FeatureMatrix`.
- **database** — in-silico digest via `sage-core` (enzyme, missed cleavages, mods, decoys);
  f64 mass recompute; mass-sorted binary-search candidate lookup. Mass-shifted decoys
  (`decoy_mass_shift`, default 11 Da) so decoys are not mass twins.
- **matching** — ppm mass matching with isotope-error offsets → Peptide-Feature Matches.
- **rt** — Klammer + positional-hydrophobicity features; gbdt RT model distilled from DeepLC.
- **calibrate** — monotone PWL calibration; **RANSAC** fit for heavily-contaminated bootstrap.
- **score** — top-K reduction, semi-supervised (mokapot-style) CV gbdt discriminant split by
  feature, RANSAC-seeded bootstrap RT calibration, target/decoy q-values.
- **protein** — binomial (Poisson-tail) protein scoring over searchable peptides; protein FDR.
- **quant** — rollup of koth per-sample intensities to peptide and protein matrices.

#### Tools
- **uno** (CLI) — runs the full pipeline; TOML config; TSV outputs.
- **uno-rt-train** — distills a DeepLC label TSV into a gbdt RT model; `--predict-seqs` for validation.

#### Validation highlights
- RT model: R² 0.93 vs DeepLC; **Pearson 0.94 vs observed RT** on 5,000 Sage-confirmed peptides.
- RANSAC calibration: median residual ~1.1 min (from contaminated best-mass seeds).
- Protein FDR controlled (0 decoys at the top); the most abundant proteins identified.

#### Ion mobility (CCS) — added
- **im** module: gbdt 1/K0 model distilled from **im2deep** (charge-aware features).
  338k-label library generated by im2deep; distilled student R² **0.992** vs im2deep.
- `uno-rt-train --im-labels` trains it; `uno --im-model` enables IM scoring.
- Scoring: per-PFM 1/K0 prediction, **per-charge** RANSAC calibration (im2deep→instrument),
  `im_diff` discriminant feature, IM-purified positives, and an orthogonal RT∩IM
  protein "seen" filter. `matching.min_charge` skips singly-charged contaminants.
- On the rapidms1 timsTOF data IM measurably cut the random hit rate (e.g. 4.2%→1.9%,
  up to ~6×) — the orthogonality works.

#### Known limitation
PSM- and protein-level depth is constrained by MS1's inherent random mass+RT coincidence
floor on this no-ion-mobility, two-proteome benchmark — the hardest case. (Was documented in
`PLAN.md`, deleted 2026-07-31 as superseded; the manuscript's Limitations section carries
this now.) The largest expected gains are ion mobility / CCS (timsTOF), FAIMS, and a leaner
search space; the user's `rapidms1` timsTOF dataset (with IM) is the natural next target.
