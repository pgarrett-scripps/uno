"""Does selection explain the optimistic within-protein q-values?

Each human peptide's protein is judged without that peptide: the protein counts as
confident only if its OTHER peptides still beat chance. Support = number of the protein's
other scored peptides in the top 35% of classifier scores against a binomial at the decoy
rate. The cut is where decoy proteins (same leave-one-out) fall to 1% of targets."""
import csv,os,pickle,sys,warnings,numpy as np
from collections import defaultdict
from scipy import stats
warnings.simplefilter('ignore')
d=pickle.load(open(os.path.expanduser('~/Repos/uno-next/experiments/matrix_diag/ionstar.pkl'),'rb')); runs=d['runs']; V=d['cell']['lfq_intensity']/2**np.array(d['offsets'])
H=[i for i,r in enumerate(runs) if d['design'][r]=='E']; L=[i for i,r in enumerate(runs) if d['design'][r]=='A']; lg=np.log2(np.where(V>0,V,np.nan)); full=(V[:,H+L]>0).all(1); move=(np.nanmean(lg[:,H],1)-np.nanmean(lg[:,L],1)>1)&full
theo=defaultdict(int)
for x in csv.DictReader(open(os.path.expanduser('~/Data/uno_lfq_paper_20260916/development/fixed_digest/ionstar.tsv')),delimiter='\t'):
    for a in x['proteins'].split(';'): theo[a]+=1
res={k:[[],[],[]] for k in('published 1% list','support without the peptide')}; base=[]
for f in open(sys.argv[1]):
    f=f.strip(); r=runs.index(os.path.basename(os.path.dirname(f))); row={int(x):c for c,x in enumerate(d['obs'][:,r]) if x>=0}
    conf={x['accession'] for x in csv.DictReader(open(os.path.join(os.path.dirname(f),'proteins.tsv')),delimiter='\t') if x['decoy']=='0' and float(x['q_value'])<=.01}
    ml=[];dec=[];hum=[];mv=[];pr=[]
    for x in csv.DictReader(open(f),delimiter='\t'):
        p=x['proteins'].split(';'); c=row.get(int(x['feature_idx'])); ml.append(float(x['ml'])); dec.append(x['decoy']=='1'); pr.append(p); hum.append(x['decoy']=='0' and all('_HUMAN' in a for a in p)); mv.append(np.nan if c is None or not full[c] else float(move[c]))
    ml,dec,hum,mv=map(np.array,(ml,dec,hum,mv)); D=np.sort(ml[dec]); tail=1-np.searchsorted(D,ml,'left')/len(D); top=ml>=np.quantile(ml,.65)
    cnt=defaultdict(int)
    for p,dd,t in zip(pr,dec,top):
        if t:
            for a in p: cnt[(dd,a)]+=1
    p0=sum(v for (dd,_),v in cnt.items() if dd)/sum(theo.values())
    n=np.array([max(theo[a]-1,1) for p in pr for a in p]); k=np.array([cnt[(dd,a)]-int(t) for p,dd,t in zip(pr,dec,top) for a in p]); who=np.repeat(np.arange(len(pr)),[len(p) for p in pr])
    s=stats.binom.logsf(k-1,n,p0); sup=np.zeros(len(pr)); np.minimum.at(sup,who,s)
    o=np.argsort(sup); fd=np.cumsum(dec[o])/np.maximum(np.cumsum(~dec[o]),1); ok=np.flatnonzero(fd<=.01); cut=sup[o][ok[-1]] if len(ok) else -np.inf
    base.append(np.nanmean(mv[dec]))
    for name,g in (('published 1% list',hum&np.array([any(a in conf for a in p) for p in pr])),('support without the peptide',hum&(sup<=cut))):
        t=tail[g]; pi=min(1,(t>.5).mean()/.5); z=np.sort(t); q=np.minimum.accumulate((pi*z*len(z)/np.arange(1,len(z)+1))[::-1])[::-1]
        for l,v in zip(res[name],(np.interp(t,z,q),mv[g],[pi])): l.append(v)
b=np.mean(base)
for name,(q,m,pi) in res.items():
    q,m=np.concatenate(q),np.concatenate(m); print(f'\n{name}: {len(q)} peptides, share wrong by scores {np.mean(pi):.0%}, by rising features {np.nanmean(m)/b:.0%}')
    for c in(.02,.05,.1,.2):
        k=(q<=c)&np.isfinite(m); n=k.sum(); x=m[k].mean() if n else 0; print(f'  claimed {c:.0%}: {(q<=c).sum()} peptides, measured {x/b:.1%} (SE {np.sqrt(max(x,1/max(n,1))*(1-x)/max(n,1))/b:.1%})')
