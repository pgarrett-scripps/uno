import pickle, sys, numpy as np
from pathlib import Path
from collections import defaultdict
sp = lambda ps: {s for s in ('HUMAN','ECOLI','YEAST') if any('_'+s in a for a in ps)}
for name in ('ionstar','validation'):
    d = pickle.load(open(Path(__file__).resolve().parents[2]/'experiments/matrix_diag'/f'{name}.pkl','rb')); runs = d['runs']; des = d['design']
    hi, lo = d['contrast'].split('_over_'); H = [i for i,r in enumerate(runs) if des[r]==hi]; L = [i for i,r in enumerate(runs) if des[r]==lo]
    V = d['cell']['lfq_intensity']; off = np.array(d['offsets'])
    hum = {g for g in d['hist'] if sp(d['groups'][g])=={'HUMAN'}}; chg = set(d['hist'])-hum
    called = {g for g in hum if d['hist'][g]['significant']}
    fc = lambda G: np.array([d['hist'][g]['log2_fold_change'] for g in G])
    nom = np.log2(3); print(f'\n== {name} {d["contrast"]} runs {len(H)} v {len(L)}; human called {len(called)}/{len(hum)}; changing tested {len(chg)}, called {sum(d["hist"][g]["significant"] for g in chg)}')
    q = lambda x: np.round(np.quantile(x,[.1,.25,.5,.75,.9]),2) if len(x) else None
    print('called human log2FC up:', q(fc([g for g in called if d['hist'][g]['log2_fold_change']>0])), 'down:', q(fc([g for g in called if d['hist'][g]['log2_fold_change']<0])))
    print('called human |FC|>=log2(1.5):', sum(abs(fc(called))>=np.log2(1.5)), ' changing log2FC', q(fc(chg)), 'uncalled human', q(fc(hum-called)))
    rows = defaultdict(list)
    for o in d['rows']:
        if o['group']: rows[o['group']].append(o['c'])
    lg = np.where(V>0, np.log2(np.where(V>0,V,1)), np.nan) - off
    rfc = np.nanmean(lg[:,H],1)-np.nanmean(lg[:,L],1)
    for lab,G in (('called up',[g for g in called if d['hist'][g]['log2_fold_change']>0]),('called down',[g for g in called if d['hist'][g]['log2_fold_change']<0]),('uncalled',hum-called)):
        n=[len(rows[g]) for g in G]; med=[np.nanmedian(rfc[rows[g]]) for g in G]
        # share of the group's linear change carried by its single largest contributor
        lin = V/2**off; top=[]; drop=[]
        for g in G:
            c=np.array(rows[g]); dl=lin[c][:,H].mean(1)-lin[c][:,L].mean(1); s=dl.sum(); t=np.argmax(dl*np.sign(s)); top.append(dl[t]/s)
            keep=np.delete(c,t); x=np.log2(lin[keep].sum(0)+1e-9) if len(keep) else None
            drop.append(np.nan if x is None else x[H].mean()-x[L].mean())
        print(f'{lab:12s} n={len(G)} rows/group {q(n)} median row FC {q(med)} top-row share of change {q(top)} group FC {q(fc(G))} FC without top row {q(np.array(drop)[np.isfinite(drop)])}')
    # any contrast direction vs. run order: per-condition mean of human group offsets
