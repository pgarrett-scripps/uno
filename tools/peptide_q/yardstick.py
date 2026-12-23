"""One bounded round: fix the yardstick, then re-measure the unchanged within-protein q-value.

Yardstick for a set of human peptides: (rising - falling share) / the same for decoys,
rows compared between the extreme mixtures (more than 2-fold), after recentring on the
half-sample mode of rows matched by human peptides of 1% proteins. Falls stand in for noise.
Step 1 plants peptides of the ABSENT species, which are wrong by construction and are not
used to define the yardstick, among the best-scoring human peptides.
Pass marks (lead, before this ran): at claimed 5% and 10%, measured <= claimed + 2 SE in both
datasets, SE at 5% at most 2.5 points. SE: bootstrap over files."""
import csv,glob,os,pickle,sys,warnings,numpy as np
from concurrent.futures import ProcessPoolExecutor
warnings.simplefilter('ignore'); sys.dont_write_bytecode=True
HOME=os.path.expanduser('~'); X=HOME+'/Repos/uno-next/experiments'; CACHE=X+'/pepcache'; os.makedirs(CACHE,exist_ok=True)
SETS={'ionstar':('E','A','YEAST',HOME+'/Data/quant_core_20260929/search/seed0/*/peptide_scores.tsv'),
      'validation':('yeast10','yeast3p3','ECOLI',HOME+'/Data/quant_core_20260929/validation_search/seed0/*/peptide_scores.tsv')}
def parse(a):
    name,f,absent=a; run=os.path.basename(os.path.dirname(f)); out=f'{CACHE}/{name}.{run}.npz'
    if not os.path.exists(out):
        d=pickle.load(open(f'{X}/matrix_diag/{name}.pkl','rb')); row={int(x):c for c,x in enumerate(d['obs'][:,d['runs'].index(run)]) if x>=0}
        conf={x['accession'] for x in csv.DictReader(open(os.path.dirname(f)+'/proteins.tsv'),delimiter='\t') if x['decoy']=='0' and float(x['q_value'])<=.01}
        v=[]
        for x in csv.DictReader(open(f),delimiter='\t'):
            p=x['proteins'].split(';'); dec=x['decoy']=='1'
            v.append((float(x['ml']),dec,not dec and all('_HUMAN' in q for q in p) and any(q in conf for q in p),not dec and all('_'+absent in q for q in p),row.get(int(x['feature_idx']),-1)))
        v=np.array(v); np.savez(out,ml=v[:,0],dec=v[:,1]>0,hc=v[:,2]>0,absent=v[:,3]>0,c=v[:,4].astype(int))
    return out
def hsm(x):
    x=np.sort(x[np.isfinite(x)])
    while len(x)>3:
        h=-(-len(x)//2); w=x[h-1:]-x[:len(x)-h+1]; s=int(w.argmin()); x=x[s:s+h]
    return x.mean()
def fold(V,a,b):
    full=(V[:,a+b]>0).all(1); l=np.log2(np.where(V>0,V,np.nan)); return np.where(full,l[:,a].mean(1)-l[:,b].mean(1),np.nan)
def files(name,rfc):
    """Per file: net movement (+1 rise, -1 fall, 0) and the unchanged q-value."""
    out=[]
    for p in PATHS[name]:
        z=np.load(p); c=z['c']; f=np.where(c>=0,rfc[c],np.nan); net=np.where(np.isfinite(f),(f>1)*1.-(f<-1),np.nan)
        D=np.sort(z['ml'][z['dec']]); tail=1-np.searchsorted(D,z['ml'],'left')/len(D); t=tail[z['hc']]; pi=min(1,(t>.5).mean()/.5); s=np.sort(t)
        q=np.minimum.accumulate((pi*s*len(s)/np.arange(1,len(s)+1))[::-1])[::-1]
        out.append(dict(net=net,dec=z['dec'],hc=z['hc'],absent=z['absent'],tail=tail,q=np.interp(t,s,q),hnet=net[z['hc']]))
    return out
def sums(x): x=x[np.isfinite(x)]; return np.array([x.sum(),len(x)])
def boot(n): return np.random.default_rng(0).integers(0,n,(4000,n))
def ratio(num,den,idx=None):
    """num, den: per-file (sum, n); share relative to decoys."""
    if idx is None: a,b=num.sum(0),den.sum(0)
    else: a,b=num[idx].sum(1).T,den[idx].sum(1).T
    return (a[0]/a[1])/(b[0]/b[1])
if __name__=='__main__':
    jobs=[(n,f,s[2]) for n,s in SETS.items() for f in sorted(glob.glob(s[3]))]
    with ProcessPoolExecutor(4) as ex: got=list(ex.map(parse,jobs))
    PATHS={n:[p for p,j in zip(got,jobs) if j[0]==n] for n in SETS}
    if sys.argv[1:]==['cache']: sys.exit()
    for name,(hi,lo,absent,_) in SETS.items():
        d=pickle.load(open(f'{X}/matrix_diag/{name}.pkl','rb')); runs=d['runs']; V=d['cell']['lfq_intensity']; V=V/2**np.array(d['offsets']); H=[i for i,r in enumerate(runs) if d['design'][r]==hi]; L=[i for i,r in enumerate(runs) if d['design'][r]==lo]
        rows=np.unique(np.concatenate([np.load(p)['c'][np.load(p)['hc']] for p in PATHS[name]])); rows=rows[rows>=0]
        rfc=fold(V,H,L); mode=hsm(rfc[rows]); F=files(name,rfc-mode); n=len(F); idx=boot(n); den=np.array([sums(f['net'][f['dec']]) for f in F])
        print(f'\n===== {name} {hi} v {lo}: {n} files, mode of human rows {mode:+.3f} log2; decoys: net rising {den.sum(0)[0]/den.sum(0)[1]:.2%}')
        print('STEP 1 planted share -> measured minus expected (SE)')
        good=np.array([sums(f['hnet'][f['q']<=.02]) for f in F]); m0=ratio(good,den); ok=True
        print(f'  best human peptides (claimed 2%), measured alone {m0:.1%} (SE {ratio(good,den,idx).std():.1%})')
        for lab,cut in ((f'{absent} peptides, any score',1.01),(f'{absent} peptides, score in the top 5% of decoys',.05)):
            bad=np.array([sums(f['net'][f['absent']&(f['tail']<cut)]) for f in F]); r=ratio(bad,den); se=ratio(bad,den,idx).std()
            line=[]
            for s in (.05,.1,.2,.4):
                e=s*(r-1); line.append(f'{s:.0%}: {e:+.1%} ({s*se:.1%})'); 
            ok&=abs(r-1)<=2*se; print(f'  {lab} (n={bad.sum(0)[1]:.0f}): known 100% wrong, measured {r:.0%} (SE {se:.0%}); planted '+', '.join(line))
        for k,ids in ((hi,H),(lo,L)):
            if len(ids)<4: continue
            a,b=[ids[0],ids[3]],[ids[1],ids[2]]; g=fold(V,a,b); G=files(name,g-hsm(g[rows])); x=np.array([sums(f['hnet']) for f in G]).sum(0); y=np.array([sums(f['net'][f['dec']]) for f in G]).sum(0)
            print(f'  same-condition split within {k}: net rising, human {x[0]/x[1]:+.2%}, decoys {y[0]/y[1]:+.2%} (should be 0)')
        print('  STEP 1', 'returns the planted share' if ok else 'DOES NOT return the planted share')
        print('STEP 2 unchanged within-protein q-value')
        for c in (.02,.05,.1,.2,1):
            x=np.array([sums(f['hnet'][f['q']<=c]) for f in F]); m=ratio(x,den); se=ratio(x,den,idx).std(); up=np.array([sums(np.maximum(f['hnet'][f['q']<=c],0)) for f in F]); un=np.array([sums(np.maximum(f['net'][f['dec']],0)) for f in F])
            v='' if c not in(.05,.1) else ' -> '+('pass' if m<=c+2*se else 'FAIL')+('' if c!=.05 or se<=.025 else ' (SE too large)')
            print(f'  claimed {c:.0%}: {x.sum(0)[1]:.0f} peptides, measured {m:.1%} (SE {se:.1%}); rises only, as before {ratio(up,un):.1%}{v}')
