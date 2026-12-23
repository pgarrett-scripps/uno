"""Rebuild the archived matrix calls and write one compact table per dataset (read-only)."""
import sys, json, gzip, pickle
from pathlib import Path
from collections import defaultdict
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path.home() / 'Repos/uno-lfq-paper/benchmark'))
from quantitative_mapping import table, native_group_assignments, admitted
import quantitative_metrics as Q
name = sys.argv[1]; D = Path.home() / 'Data/uno_lfq_paper_20260916'; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
study = D / ('development/ionstar' if name == 'ionstar' else 'validation/study')
manifest = json.loads((study/'aligned/matrix_manifest.json').read_text())
runs = [r['name'] for r in manifest['runs']]; nr, nc = len(runs), manifest['n_consensus']
F = ['lfq_intensity','lfq_q_value','lfq_hybrid_score','lfq_isotope_pattern','lfq_coelution','lfq_apex_rt','lfq_expected_rt','lfq_observed_mz','lfq_expected_mz','lfq_preceding_signal_fraction']
cell = {f: np.full((nc, nr), np.nan, 'f8') for f in F}
obs = np.full((nc, nr), -1, 'i8'); mbr = np.zeros((nc, nr), bool); owner = np.zeros((nc, nr), 'i1'); compete = np.full((nc, nr), -1, 'i8')
own_names = {}; meta = {}
with open(study/'aligned/lfq_matrix.long.tsv') as fh:
    h = fh.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(h)}
    fi = [(f, ix[f]) for f in F]
    for line in fh:
        t = line.rstrip('\n').split('\t')
        if t[2] != 'target': continue
        c, r = int(t[0]), int(t[1])
        for f, i in fi:
            if t[i]: cell[f][c, r] = float(t[i])
        if t[3]: obs[c, r] = int(t[3])
        mbr[c, r] = t[ix['lfq_is_mbr']] == 'true'
        owner[c, r] = own_names.setdefault(t[ix['lfq_ownership_status']], len(own_names))
        if t[ix['lfq_competing_consensus_id']]: compete[c, r] = int(t[ix['lfq_competing_consensus_id']])
        if c not in meta: meta[c] = (t[ix['charge']], t[ix['mass']], t[ix['rt']], int(t[ix['n_contributing_runs']]), float(t[ix['group_qvalue']] or 'nan'))
V = cell['lfq_intensity']; assert np.isfinite(V).all()
key = lambda ch, m, rt, v: (int(ch), f'{float(m):.5f}', f'{float(rt):.4f}', tuple(float(f'{x:.5e}') for x in v))
lookup = defaultdict(list)
for c, (ch, m, rt, *_ ) in meta.items(): lookup[key(ch, m, rt, V[c])].append(c)
src = study/f'matrix_search/seed{seed}'; rows = list(table(src/'lfq.tsv'))
conf = admitted(src/'proteins.tsv'); groups, assign = native_group_assignments(rows, conf)
out = []
for row in rows:
    ids = lookup[key(row['charge'], row['mass'], row['rt'], [float(row[r]) for r in runs])]; assert len(ids) == 1
    g = assign.get((row['decoy'], row['peptide']))
    out.append(dict(c=ids[0], pep=row['peptide'], decoy=row['decoy'] == '1', proteins=row['proteins'].split(';'), group=g[1] if g and g[0] == '0' else None))
gd = json.load(gzip.open(D/f'analysis/{name}_seed{seed}_matrix/group_data.json.gz')); arm = gd['arms']['matrix_native']
contrast = 'E_over_A' if name == 'ionstar' else 'yeast10_over_yeast3p3'
assert gd['runs'] == runs
tot = defaultdict(lambda: np.zeros(nr))
for o in out:
    if o['group']: tot[o['group']] += V[o['c']]
for g in arm['groups']: assert np.allclose(tot[g['group']], g['raw_values']), g['group']
norm = json.load(open(D/f'analysis/{name}_seed{seed}_matrix/report.json'))['arms']['matrix_native']['normalization']
hist = {}
for r in arm['contrasts'][contrast]: hist[arm['groups'][r['row']]['group']] = r
hum = [g for g in hist if Q.species(groups[('0', g)]) == 'HUMAN' and hist[g]['significant']]
allc = [g for g in hist if hist[g]['significant']]
print(name, 'called', len(allc), 'human', len(hum), 'up', sum(hist[g]['log2_fold_change'] > 0 for g in hum), 'tested human', sum(Q.species(groups[('0', g)]) == 'HUMAN' for g in hist), {k: v for k, v in own_names.items()})
pickle.dump(dict(runs=runs, design={r: gd['design'][r]['condition'] for r in runs}, cell=cell, obs=obs, mbr=mbr, owner=owner, own_names=own_names, compete=compete, meta=meta, rows=out, hist=hist, groups={g: groups[('0', g)] for g in hist}, offsets=norm['log2_offsets'], conf=conf, contrast=contrast), open(Path(__file__).resolve().parents[2]/'experiments/matrix_diag'/f'{name}{seed or ""}.pkl', 'wb'))
