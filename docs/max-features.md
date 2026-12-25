# Searching only the most intense features

`--max-features N`, or `max_features = N` under `[matching]`, keeps a feature of a run only if

- its apex intensity is among the N highest of all features of the run (ties at the limit are kept), and
- it has charge 2 or more, and
- it has at least 3 scans.

N is counted before the charge and scan conditions, so fewer than N features usually remain. The three
conditions were only tested together, so there is no switch for one of them.

The option is off by default, and uno never switches it on by itself. uno prints the number of features
before and after the cut and writes both, with N, to the run manifest (`feature_cut`).

## When to use it

For long Orbitrap runs with several hundred thousand features, with N = 100000. No other N is suggested.
A long run has so many features that many match a peptide mass by chance; removing the weak ones lowers this
background.

Each search was compared with the same search without the cut. Error rates were estimated from *Arabidopsis*
proteins added to the database. "Proteins" are protein groups at uno's own 1% FDR, and "depth" is the length of
the list at 5% estimated error. Ratios are medians over runs of the median over three seeds.

| Data | Features per run | Proteins | Depth |
| --- | --- | --- | --- |
| PXD028735, 5 Orbitrap runs, used to choose the cut | 411,000 to 445,000 | 1.28 times | 1.14 times |
| PXD030780, 25 Orbitrap Fusion Lumos runs, one planned test | 313,000 to 332,000 | 2.33 times (1.34 in the worst case) | 1.75 times (1.21 in the worst case) |

The estimated error of the 1% lists with the cut was 1.2% and 1.0%.

PXD030780 needs a caution. Without the cut, 9 of the 75 searches gave no protein at all, so their ratio is not
defined. The planned evaluation program did not provide for this: it returned undefined medians and printed FAIL.
The ratios in the table count a search without proteins as one protein, as a second program written before the
searches did. The worst case, computed afterwards, counts those ratios as 0; all criteria are still met, the
one on depth narrowly (95% interval of the ratio from 1.006). Most of the gain is in searches that did badly without
the cut. Where the search without it already gave 2,000 proteins or more, the cut gave 1.07 times the proteins
and 0.94 times the depth.

## When not to use it

- Short runs: on 6 five-minute runs and 12 Astral runs of 0.2 to 100 ng (52,000 to 101,000 features), there was
  no gain in general, and the criterion for "no harm" was missed at 0.2 ng.
- One FAIMS run with 101,000 features lost 5 to 17% of its proteins at 2% and 5% estimated error.
- Quantification of single runs: about 18% fewer peptide ions are quantified.

It has not been tested with the aligned abundance matrix, on timsTOF data or on data from other instruments than those
above.

## Input

The option works with `--features` and `--raw`. It needs the apex intensity and the number of scans of every
feature, and uno stops with an error where one is missing:

- biosaur2 tables: `intensityApex` and `nScans`.
- koth tables: `intensityApex` and `elution_profile`. koth's `nScans` adds up the scans of all isotope peaks and is
  not used.
- `--matrix` and `--matrix-long` do not hold the number of scans, so the option is refused there.
