# Confirmation of the moderated t with treat on PXD030780

Written before any file was converted or searched. Design and marks: the lead's note
`2026-12-23-treat-confirmation.md`; approved by the user 2026-12-23.

Data: 25 unfractionated runs, Orbitrap Fusion Lumos, five groups of five injections of ONE
mixed sample. Human 60% throughout; E. coli 5 / 7.5 / 10 / 15 / 20%; yeast 35 / 32.5 / 30 / 25 /
20%. Never used with uno, as far as a search of our repositories shows. Same laboratory and
nearly the same design as IonStar: new data, not an independent setting.

Frozen
- conversion (same ProteoWizard image and filter), features, alignment, search, FASTA and uno
  binary (62a9013f) as for PXD028735; `ratio` and `sum` abundance; seeds 0, 1, 2
- test: moderated t with treat at 1.2-fold (`moderated_tests.py`), BH at 5%, one variance per
  protein from all five groups, at least two peptides, values in at least 4 of 5 runs per side
- the runs are the replicates: there is one preparation per group, so nothing is averaged. The
  rule that averages injections of one preparation is NOT tested here, nor is variation
  between preparations
- all ten pairs of groups; proteins of one species only; a call is true if its species changes
  and the sign is right

Marks, each seed judged on the pooled pairs, two of three seeds decide
1. human share of the calls with treat at most 5%
2. that share below Welch's: 95% interval of the ratio, resampling protein groups, below 1.
   No human call with treat passes
3. true calls where the true ratio is 1.5 or more, 1.5 included: at least 0.85 times Welch
INCONCLUSIVE if Welch on ratio abundance makes fewer than 20 human calls in the median seed.
Reported: every pair and species; true ratios under 1.2 (lost by design) and 1.2 to 1.5; human
share at Welch's number of true calls; Welch on `sum` abundance, a second look at the ratio fix.

Input check: every raw file must have PRIDE's size (PRIDE gives no checksums). A damaged MS1
spectrum (empty, m/z out of order, unreadable, intensity above 1e13) or a wrong spectrum count
stops the run. Findings in MS2 spectra are reported only: the pipeline does not read them, and
ion-trap MS2 spectra can be empty.
The judge itself checks the hashes of all frozen files and takes exactly seeds 0, 1 and 2.
One run, no second fold change, no change after the first search.

Rehearsal: `design_rehearsal_PXD028735.json` on the PXD028735 outputs. Welch reproduces that
confirmation exactly for `sum` and `ratio`; treat gives 0.6 / 1.5 / 1.0% human calls there.

Frozen 2026-12-23, before any conversion: 25 raw files, 36,365,605,608 bytes, every size equal
to PRIDE's. Hashes of raw files, programs and settings: `results/frozen_PXD030780.json` (home
folder shortened to ~; sha256 of the original `experiments/pxd030780/frozen.json` is
d6bb5718deecd1a4ca60ccdc7d421be6c1055a0f448929f894125cd56556ecca).
The computer rebooted during the download: E01-E05 were downloaded again from the start.
