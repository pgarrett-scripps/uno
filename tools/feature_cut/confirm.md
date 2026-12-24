# The one confirmation of the 100k feature cut: PXD030780, 25 Orbitrap Fusion Lumos runs

Written before any search of these runs as single files. Used before for one abundance test, with identifications
from an aligned matrix; no identification setting was chosen on it.

Arms: base (all features) and t100 (charge 2+, 3+ scans, among the 100,000 most intense of the run), both from the
same koth 0.12.0 table (uno's bundled profile) by --features, uno 05880d00, bundled settings, seeds 0-2: 150 searches.
FASTA: human, yeast, E. coli and Arabidopsis with shared peptides cut out, as in development; r recounted from the file.

Per run: median over seeds of t100 / base in the same seed. 95% interval of the median over the 25 runs: runs
resampled within groups A-E, 10,000 times, seed 1. Development passed by route 1, so depth is judged at 5%.
PASS needs all four:
1. own-1% target groups: median ratio at least 1.10
2. its interval above 1
3. depth at 5% estimated error: interval of the median ratio above 1
4. pooled own-1% estimate of t100 at most 1.5% (Arabidopsis x (1 + 1/r) / groups over the 25 lists of a seed; median seed)
Printed as well: depth at 1, 2, 3 and 10%, per group A-E, the number of features per run, base's estimate, groups lost.
One judgement. FAIL closes the cut, no other N. PASS is proposed to the user as an option; a default is their decision.
Runs only after the harm check has been read by the lead.
