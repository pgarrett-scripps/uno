Why does the matrix workflow call constant human groups? Read-only analysis of the
archive in `~/Data/uno_lfq_paper_20260916`. Run in this order, for `ionstar` and
`validation` (PXD007683), with numpy and scipy:

1. `extract.py DATASET [SEED]`: rebuild the archived calls, check every protein rollup
   and write one pickle under `experiments/matrix_diag`.
2. `shape.py`: size of the false calls and the share carried by the largest row.
3. `tests.py DATASET`: the driver rows against intensity-matched rows.
4. `misid.py KEY ..` and `noise.py KEY ..`: all rows, decoy rows and seeds 1 and 2
   (`ionstar1`, `ionstar2`, ...).
