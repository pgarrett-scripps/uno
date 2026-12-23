"""Independent check of the lead's rollup (pairwise median ratios) and mode offsets.

  rollup_check.py KEY ..      pickles from extract.py

Every group with a target identity is rolled up, not only the groups tested in one contrast.
Reports every condition pair, and same-condition splits where every call is false."""
import itertools, pickle, sys, warnings, numpy as np
from collections import defaultdict
from pathlib import Path
warnings.simplefilter('ignore'); sys.dont_write_bytecode=True
sys.path.insert(0,str(Path.home()/'Repos/uno-lfq-paper/benchmark')); import quantitative_metrics as Q
HERE=Path(__file__).resolve().parents[2]/'experiments/matrix_diag'

def components(adj):
    n=len(adj); lab=-np.ones(n,int); k=0
    for s in range(n):
        if lab[s]<0 and adj[s].any():
            todo=[s]; lab[s]=k
            while todo:
                for j in np.flatnonzero(adj[todo.pop()]&(lab<0)): lab[j]=k; todo.append(j)
            k+=1
    return lab,k
def rollup(L):
    """Per-run log2 level, mean zero within each connected set of runs; (levels, n sets)."""
    D=L[:,:,None]-L[:,None,:]; n=np.isfinite(D).sum(0); ok=(n>=min(2,len(L)))&~np.eye(L.shape[1],dtype=bool)
    R=np.where(ok,np.nanmedian(D,0),0.); lab,k=components(ok); y=np.full(L.shape[1],np.nan)
    for c in range(k):
        i=np.flatnonzero(lab==c); A=ok[np.ix_(i,i)]; lap=np.diag(A.sum(1))-A
        y[i]=np.linalg.pinv(lap.astype(float))@R[np.ix_(i,i)].sum(1)
    return y,k
def mode(x):
    x=np.sort(x[np.isfinite(x)])
    while len(x)>3:
        h=-(-len(x)//2); w=x[h-1:]-x[:len(x)-h+1]; s=int(w.argmin()); x=x[s:s+h]
    return x.mean()
sp=lambda ps:Q.species(ps)
if __name__=='__main__':
  for key in sys.argv[1:]:
    d=pickle.load(open(HERE/f'{key}.pkl','rb')); runs=d['runs']; V=d['cell']['lfq_intensity']; G=defaultdict(list); P=defaultdict(set)
    for o in d['rows']:
        if o['group']:
            G[o['group']].append(o['c'])
            if (V[o['c']]>0).any(): P[o['group']].add(o['pep'])
    names=sorted(G); lab=np.array([sp([n]) for n in names]); cnt=[len(P[n]) for n in names]
    tot=np.array([V[G[n]].sum(0) for n in names]); old,_=Q.normalize(tot,50)
    res=[rollup(np.log2(np.where(V[G[n]]>0,V[G[n]],np.nan))) for n in names]; Y=np.array([r[0] for r in res]); split=np.array([r[1]>1 for r in res])
    Y-=np.nanmean(Y,1,keepdims=True); off=np.array([mode(Y[:,j]) for j in range(len(runs))]); new=Y-off
    joined=np.where(split[:,None],np.nan,new)
    amt=dict(A=1,B=1.5,C=2,D=2.5,E=3) if 'ionstar' in key else dict(yeast3p3=1,yeast5=1.5,yeast10=3)
    cond={c:[i for i,r in enumerate(runs) if d['design'][r]==c] for c in amt}
    print(f'\n== {key}: {len(names)} groups; runs fall into unconnected sets in {split.sum()} ({split[np.array(cnt)>=2].sum()} with 2+ peptides)')
    print('contrast        | sum: human/all calls, true, |err| | pairwise+mode: human/all, true, |err| | same, unconnected groups dropped')
    T=np.zeros((3,3),int)
    def row(X,a,b,fold):
        r=Q.contrast(X,a,b,cnt)['rows']; s=[x for x in r if x['significant']]; h=sum(lab[x['row']]=='HUMAN' for x in s)
        t=sum(lab[x['row']]!='HUMAN' and x['log2_fold_change']>0 for x in s); e=[abs(x['log2_fold_change']-np.log2(fold)) for x in r if lab[x['row']]!='HUMAN']
        return h,len(s),t,np.median(e),len(r)
    for lo,hi in itertools.combinations(amt,2):
        out=[row(X,cond[lo],cond[hi],amt[hi]/amt[lo]) for X in (old,new,joined)]
        for k,o in enumerate(out): T[k]+=o[:3]
        print(f'{hi}/{lo:12s} | '+' | '.join(f'{h}/{n} = {h/max(n,1):5.1%}, {t}, {e:.3f} (tested {m})' for h,n,t,e,m in out))
    print('all contrasts   | '+' | '.join(f'{h}/{n} = {h/max(n,1):.1%}, true {t}' for h,n,t in T))
    nul=np.zeros((3,2),int); k=0
    for c,i in cond.items():
        if len(i)!=4: continue
        for j in i[1:]:
            a=[i[0],j]; b=[x for x in i if x not in a]; k+=1
            for m,X in enumerate((old,new,joined)):
                r=Q.contrast(X,a,b,cnt)['rows']; nul[m]+=[sum(x['significant'] for x in r),len(r)]
    if k: print(f'same-condition 2 v 2 splits ({k}): false calls/tests '+' | '.join(f'{a}/{b}' for a,b in nul))
