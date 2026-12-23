"""Peptide error rate inside 1% proteins, estimated from decoys and checked by quantity.

A random human peptide lands on a rising (E. coli) feature as often as a decoy does, so
rising share among human peptides / rising share among decoys = share that is wrong."""
import csv,os,sys,pickle,warnings,numpy as np
warnings.simplefilter('ignore')
d=pickle.load(open(os.path.expanduser('~/Repos/uno-next/experiments/matrix_diag/ionstar.pkl'),'rb')); runs=d['runs']; V=d['cell']['lfq_intensity']/2**np.array(d['offsets'])
H=[i for i,r in enumerate(runs) if d['design'][r]=='E']; L=[i for i,r in enumerate(runs) if d['design'][r]=='A']; lg=np.log2(np.where(V>0,V,np.nan)); full=(V[:,H+L]>0).all(1); move=(np.nanmean(lg[:,H],1)-np.nanmean(lg[:,L],1)>1)&full
rows=[]
for f in open(sys.argv[1]):
    f=f.strip(); run=os.path.basename(os.path.dirname(f)); r=runs.index(run); o=d['obs'][:,r]; row={int(x):c for c,x in enumerate(o) if x>=0}
    conf={x['accession'] for x in csv.DictReader(open(os.path.join(os.path.dirname(f),'proteins.tsv')),delimiter='\t') if x['decoy']=='0' and float(x['q_value'])<=.01}
    ml=[];dec=[];hc=[];mv=[]
    for x in csv.DictReader(open(f),delimiter='\t'):
        p=x['proteins'].split(';'); c=row.get(int(x['feature_idx'])); ml.append(float(x['ml'])); dec.append(x['decoy']=='1')
        hc.append(x['decoy']=='0' and any(a in conf for a in p) and all('_HUMAN' in a for a in p)); mv.append(np.nan if c is None or not full[c] else float(move[c]))
    ml,dec,hc,mv=map(np.array,(ml,dec,hc,mv)); D=np.sort(ml[dec]); tail=1-np.searchsorted(D,ml,'left')/len(D)  # share of decoys scoring at least this
    t=tail[hc]; pi=min(1,(t>.5).mean()/.5); s=np.sort(t); q=np.minimum.accumulate((pi*s*len(s)/np.arange(1,len(s)+1))[::-1])[::-1]; qq=np.interp(t,s,q)
    rows.append((run[4:6],hc.sum(),pi,t,qq,mv[hc],np.nanmean(mv[dec]),[(q<=c).sum() for c in(.01,.05,.1,.2)],np.nanmean(mv[dec&(tail<.1)]),np.nanmean(mv[dec&(tail>.5)])))
print('run, human peptides of 1% proteins, share wrong (score mixture), share wrong (rising features), accepted at conditional q<=1,5,10,20%, rising share: all decoys, top-10% decoys, bottom-half decoys')
for r in rows: print(r[0],r[1],f'{r[2]:.0%}',f'{np.nanmean(r[5])/r[6]:.0%}',r[7],f'{r[6]:.1%} {r[8]:.1%} {r[9]:.1%}')
t=np.concatenate([r[3] for r in rows]); q=np.concatenate([r[4] for r in rows]); m=np.concatenate([r[5] for r in rows]); base=np.mean([r[6] for r in rows])
print('\ncumulative: conditional q cut | peptides | estimated wrong | wrong by rising features (binomial SE)')
for c in(.01,.02,.05,.1,.2,.3,1):
    k=(q<=c)&np.isfinite(m); n=k.sum(); x=m[k].mean() if n else np.nan; print(f'{c:.0%} | {(q<=c).sum()} | {q[q<=c].max() if (q<=c).any() else 0:.1%} | {x/base:.1%} ({np.sqrt(max(x,1/n)*(1-x)/n)/base:.1%})' if n else f'{c:.0%} | 0')
