# Harm check of the 100k cut on short runs, fixed before any of its searches

18 scoreboard files (6 DirectMS1 five-minute runs; Astral 100 ng, 10 ng, 1 ng, 200 pg, three each), two input arms
(biosaur2 table; koth 0.12.0 table with uno's bundled profile), seeds 0-2. The scoreboard's own FASTA, RT model and
config. base and t100 read the same table by --features with the same uno binary (05880d00).
t100 as in development: charge 2+, 3+ scans, and among the 100,000 most intense of the run.
`clean` (no intensity condition) is searched only where its table differs from t100's; elsewhere the two are the same
rows, so any change there comes from charge and scans alone.

Depth: scoreboard definition, human proteins at a yeast/human ratio (yeast scaled by database size) of at most 1, 2,
5%, yeast first within ties. Unit = file in one input arm: median over seeds of t100 / base in the same seed.
Marks (from the lead's note): median over the 36 units at least 0.98, at 5% and at 2%; no load group under 0.95.
Load group = the 6 (Astral) or 12 (DirectMS1) units of one load, both input arms, median, at 5% and at 2%. Each input
arm is printed too, without a mark. Yardstick: base with seed s+1 / base with seed s.
If a group fails the cut is not adjusted.

Reading, fixed by the lead on 2026-12-24 before any of these searches had been read: PASS = the option can be used on
any run. FAIL = it is offered only for runs with more than 100,000 features. Either way the arm is not changed, no new
variant is tried on these files, and the PXD030780 confirmation goes ahead.
