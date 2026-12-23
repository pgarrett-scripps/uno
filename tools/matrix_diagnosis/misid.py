"""Checks that do not select rows by their own change."""
import pickle, sys, warnings, numpy as np
from pathlib import Path
from collections import defaultdict
from scipy import stats
warnings.simplefilter('ignore'); HERE=Path(__file__).resolve().parents[2]/'experiments/matrix_diag'
sp=lambda ps:{s for s in ('HUMAN','ECOLI','YEAST') if any('_'+s in a for a in ps)}
sys.path.insert(0,str(Path.home()/'Repos/uno-lfq-paper/benchmark')); import quantitative_metrics as Q
def welch(x,y):
    n,m=np.isfinite(x).sum(1),np.isfinite(y).sum(1); a,b=np.nanvar(x,1,ddof=1)/n,np.nanvar(y,1,ddof=1)/m
    t=(np.nanmean(y,1)-np.nanmean(x,1))/np.sqrt(a+b); df=(a+b)**2/(a**2/(n-1)+b**2/(m-1)); return np.where((n>1)&(m>1),2*stats.t.sf(abs(t),df),np.nan)
_x=np.random.default_rng(1).normal(size=(50,7)); assert np.allclose(welch(_x[:,:3],_x[:,3:]),stats.ttest_ind(_x[:,:3],_x[:,3:],axis=1,equal_var=False).pvalue)
for key in sys.argv[1:]:
    d=pickle.load(open(HERE/f'{key}.pkl','rb')); runs=d['runs']; des=d['design']; hi,lo=d['contrast'].split('_over_')
    H=[i for i,r in enumerate(runs) if des[r]==hi]; L=[i for i,r in enumerate(runs) if des[r]==lo]; V=d['cell']['lfq_intensity']; lin=V/2**np.array(d['offsets'])
    lg=np.where(V>0,np.log2(np.where(V>0,lin,1)),np.nan); rfc=np.nanmean(lg[:,H],1)-np.nanmean(lg[:,L],1); p=welch(lg[:,L],lg[:,H])
    move=(rfc>1)&(p<.01); full=(V[:,H+L]>0).all(1); CH='ECOLI' if 'ECOLI' in str(d['groups']) and 'ionstar' in key else 'YEAST'
    hist=d['hist']; hum=[g for g in hist if sp(d['groups'][g])=={'HUMAN'}]; grp=defaultdict(list)
    for o in d['rows']:
        if o['group']: grp[o['group']].append(o['c'])
    hr=np.array([c for g in hum for c in grp[g]]); dr=np.array([o['c'] for o in d['rows'] if o['decoy']]); ch=np.array([c for g in hist if sp(d['groups'][g])=={CH} for c in grp[g]])
    asg={o['c'] for o in d['rows']}; free=np.array([c for c in range(len(V)) if c not in asg])
    f=lambda x:x[full[x]]
    print(f'\n== {key}: share of rows moving like {CH} (log2FC>1, row p<0.01): human rows {move[f(hr)].mean():.2%} of {len(f(hr))}, DECOY rows {move[f(dr)].mean():.2%} of {len(f(dr))}, rows without identity {move[f(free)].mean():.2%}, {CH} rows {move[f(ch)].mean():.1%}; {CH} rows not moving (|log2FC|<0.4) {(abs(rfc[f(ch)])<.4).mean():.1%}')
    print('  median log2FC of moving rows: human',round(np.median(rfc[f(hr)][move[f(hr)]]),2),'decoy',round(np.median(rfc[f(dr)][move[f(dr)]]),2),CH,round(np.median(rfc[f(ch)][move[f(ch)]]),2))
    w=move[f(hr)].mean()/move[f(dr)].mean(); print(f'  implied share of human rows with a random identity: {w:.0%} (moving human rows / moving decoy rows)')
    up=[g for g in hum if hist[g]['significant'] and hist[g]['log2_fold_change']>0]; one=[g for g in up if move[grp[g]].any()]
    has=[g for g in hum if move[grp[g]].any()]; print(f'  up-called human groups holding a moving row {len(one)}/{len(up)}; uncalled human groups holding one {len([g for g in has if not hist[g]["significant"]])}/{len([g for g in hum if not hist[g]["significant"]])}; human groups with any moving row {len(has)}/{len(hum)}')
    top=[max(lin[grp[g]][:,L+H].sum(1))/lin[grp[g]][:,L+H].sum() for g in hum]
    sh=lambda G:np.median([lin[[c for c in grp[g] if move[c]]][:,H].sum()/lin[grp[g]][:,H].sum() for g in G]); print(f'  moving rows carry a median {sh(one):.0%} of the intensity in called groups, {sh([g for g in has if not hist[g]["significant"]]):.0%} in uncalled groups holding one')
    tot=np.array([V[grp[g]].sum(0) for g in hist]); logs,_=Q.normalize(tot,50); names=list(hist)
    ih=np.array([names.index(g) for g in hum]); cnt=[9]*len(names)
    def calls(lx): 
        r=Q.contrast(lx,L,H,cnt)['rows']; s={names[x['row']]:x for x in r if x['significant']}; hs=[g for g in hum if g in s]; return sum(s[g]['log2_fold_change']>0 for g in hs),sum(s[g]['log2_fold_change']<0 for g in hs),len(s)-len(hs)
    cen=logs-np.nanmedian(logs[ih],0); print('  human calls up/down, other calls: as published',calls(logs),'| centred on human groups (uses the truth)',calls(cen))
    keep=np.array([np.where(True,V[[c for c in grp[g] if not move[c]]].sum(0) if any(not move[c] for c in grp[g]) else 0,0) if g in set(hum) else V[grp[g]].sum(0) for g in hist]); k,_=Q.normalize(keep,50); print('  moving rows removed from human groups (uses the truth)',calls(k))
