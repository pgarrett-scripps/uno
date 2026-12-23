"""Three tests on the consensus rows that drive false 'up' calls of human groups.
Control: rows of uncalled human groups, matched 20:1 on log2 mean intensity (nearest).
Second control: the largest-contributing row of uncalled human groups, matched the same way."""
import pickle, sys, csv, warnings, numpy as np
from pathlib import Path
from collections import defaultdict
warnings.simplefilter('ignore')
HERE=Path(__file__).resolve().parents[2]/'experiments/matrix_diag'; D=Path.home()/'Data/uno_lfq_paper_20260916'
sp=lambda ps:{s for s in ('HUMAN','ECOLI','YEAST') if any('_'+s in a for a in ps)}
AA=dict(G=57.021463735,A=71.037113805,S=87.032028435,P=97.052763875,V=99.068413945,T=101.047678505,C=103.009184505+57.02146,L=113.084064015,I=113.084064015,N=114.04292747,D=115.026943065,Q=128.05857754,K=128.09496305,E=129.042593135,M=131.040484645,H=137.058911875,F=147.068413945,R=156.10111105,Y=163.063328575,W=186.07931298)
name=sys.argv[1]; study=D/('development/ionstar' if name=='ionstar' else 'validation/study'); CH='ECOLI' if name=='ionstar' else 'YEAST'
d=pickle.load(open(HERE/f'{name}.pkl','rb')); runs=d['runs']; des=d['design']; hi,lo=d['contrast'].split('_over_')
H=[i for i,r in enumerate(runs) if des[r]==hi]; L=[i for i,r in enumerate(runs) if des[r]==lo]
V=d['cell']['lfq_intensity']; off=np.array(d['offsets']); lin=V/2**off; hist=d['hist']; meta=d['meta']; nc=len(V)
mass=np.array([float(meta[c][1]) for c in range(nc)]); rt=np.array([float(meta[c][2]) for c in range(nc)]); z=np.array([int(meta[c][0]) for c in range(nc)]); ncon=np.array([meta[c][3] for c in range(nc)])
rowof={o['c']:o for o in d['rows']}; grp=defaultdict(list)
for o in d['rows']:
    if o['group']: grp[o['group']].append(o['c'])
species_g={g:sp(d['groups'][g]) for g in hist}
hum=[g for g in hist if species_g[g]=={'HUMAN'}]; up=[g for g in hum if hist[g]['significant'] and hist[g]['log2_fold_change']>0]; un=[g for g in hum if not hist[g]['significant']]
def top(g):
    c=np.array(grp[g]); return c[np.argmax(lin[c][:,H].mean(1)-lin[c][:,L].mean(1))]
drivers=np.array([top(g) for g in up]); others=np.array([c for g in up for c in grp[g] if c!=top(g)])
ctl=np.array([c for g in un for c in grp[g]]); ctop=np.array([top(g) for g in un])
allc=np.r_[lin[:,H],lin[:,L]] if False else None
I=np.log2(lin[:,H+L].mean(1)+1)
def matched(pool,k):
    return [pool[np.argsort(abs(I[pool]-I[c]),kind='stable')[:k]] for c in drivers]
M=matched(ctl,20); M2=matched(ctop,5)
lg=np.where(V>0,np.log2(np.where(V>0,lin,1)),np.nan); rfc=np.nanmean(lg[:,H],1)-np.nanmean(lg[:,L],1)
chrows=np.array([c for g in hist if species_g[g]=={CH} for c in grp[g]])
print(f'\n##### {name}: {len(drivers)} driver rows, {len(ctl)} rows in {len(un)} uncalled human groups; log2 intensity drivers {np.median(I[drivers]):.1f}, matched {np.median(I[np.concatenate(M)]):.1f}')
qq=lambda x:np.round(np.nanquantile(x,[.1,.25,.5,.75,.9]),2)
print('row log2FC (10,25,50,75,90%): drivers',qq(rfc[drivers]),'matched',qq(rfc[np.concatenate(M)]),'other rows of called groups',qq(rfc[others]),f'{CH} rows',qq(rfc[chrows]))
rng=np.random.default_rng(0); B=2000; idx=rng.integers(0,len(drivers),(B,len(drivers)))
def report(label,f,binary=True):
    f=np.asarray(f,float); x=f[drivers]
    s=f'{label:58s}'
    for m,t in ((M,'matched'),(M2,'top row of uncalled')):
        y=np.array([np.nanmean(f[k]) for k in m]); 
        if binary:
            a,b=np.nanmean(x),np.nanmean(y); o=lambda p,q:(p+.5/len(x))*(1-q+.5/len(x)/5)/((1-p+.5/len(x))*(q+.5/len(x)/5))
            bs=np.sort([o(np.nanmean(x[i]),np.nanmean(y[i])) for i in idx]); 
            s+=f' | {t}: {a:.1%} v {b:.1%}, diff {a-b:+.1%}, OR {o(a,b):.2f} ({bs[50]:.2f}-{bs[1949]:.2f})'
        else:
            df=x-y; bs=np.sort([np.nanmean(df[i]) for i in idx]); s+=f' | {t}: {np.nanmean(x):.2f} v {np.nanmean(y):.2f}, diff {np.nanmean(df):+.2f} ({bs[50]:+.2f} to {bs[1949]:+.2f})'
    print(s)
# --- theoretical peptides with predicted RT
def digest():
    seqs=defaultdict(set); acc=None; buf=[]
    def flush():
        if not acc: return
        s=''.join(buf); st=0; n=len(s); cuts=[0]+[i+1 for i in range(n-1) if s[i] in 'KR' and s[i+1]!='P']+[n]
        fr=[(a,b) for a,b in zip(cuts,cuts[1:])]
        if s[:1]=='M': fr.append((1,cuts[1]))
        for a,b in fr:
            if 7<=b-a<=50 and all(x in AA for x in s[a:b]): seqs[s[a:b]].add(acc)
    for line in open(study/'database.fasta'):
        if line[0]=='>': flush(); acc=line[1:].split()[0]; buf=[]
        else: buf.append(line.strip())
    flush(); return seqs
pep=digest(); pred={}
rc=next(iter((D/('development' if name=='ionstar' else 'validation/study')/'rt-cache').glob('*.tsv')))
for line in open(rc):
    t=line.rstrip('\n').split('\t')
    if len(t)==2 and t[0] in pep:
        try: pred[t[0]]=float(t[1])
        except ValueError: pass
S=np.array([s for s in pep if s in pred]); pm=np.array([sum(AA[a] for a in s)+18.0105647 for s in S]); pr=np.array([pred[s] for s in S])
sps=[sp(pep[s]) for s in S]; isH=np.array(['HUMAN' in x for x in sps]); isC=np.array([x=={CH} for x in sps])
confc={a for a in d['conf'] if CH in a}; confh={a for a in d['conf'] if '_HUMAN' in a}
idc=np.array([bool(pep[s]&confc) for s in S])&isC; idh=np.array([bool(pep[s]&confh) for s in S])&isH
# calibration on rows of uncalled human groups
P=np.array([pred.get(rowof[c]['pep'],np.nan) for c in ctl]); ok=np.isfinite(P); o=np.argsort(P[ok]); px,ox=P[ok][o],rt[ctl][ok][o]
bins=np.array_split(np.arange(len(px)),60); bx=np.array([np.median(px[b]) for b in bins]); by=np.maximum.accumulate([np.median(ox[b]) for b in bins])
cal=lambda x:np.interp(x,bx,by); res=ox-cal(px); srt=1.4826*np.median(abs(res-np.median(res)))
tm={s:m for s,m in zip(S,pm)}
pp=np.array([(mass[c]-tm[rowof[c]['pep']])/tm[rowof[c]['pep']]*1e6 for c in ctl if rowof[c]['pep'] in tm]); mono=pp[abs(pp)<15]; sh=np.median(mono); sm=1.4826*np.median(abs(mono-sh))
print(f'calibration: mass shift {sh:.2f} sd {sm:.2f} ppm; RT sd {srt:.2f} min; theoretical {CH} peptides {isC.sum()}, from identified {CH} proteins {idc.sum()}; human {isH.sum()}, identified {idh.sum()}')
me=np.full(nc,np.nan); re_=np.full(nc,np.nan)
for c in set(drivers)|set(np.concatenate(M))|set(np.concatenate(M2)):
    q=rowof[c]['pep']
    if q in tm:
        x=(mass[c]-tm[q])/tm[q]*1e6
        if abs(x)<15: me[c]=abs(x-sh)
        re_[c]=abs(rt[c]-cal(pred[q]))
report('d1 |mass error| of the assigned peptide (ppm)',me,False); report('d2 |RT error| of the assigned peptide (min)',re_,False)
if len(sys.argv)>2: sys.exit()
prt=cal(pr)
def hits(mask,tolm,tolr,dm=0.0):
    oo=np.argsort(pm[mask]); mm=pm[mask][oo]; rr=prt[mask][oo]; ss=S[mask][oo]; out=np.zeros(nc)
    for c in WANT:
        t=(mass[c]+dm)/(1+sh*1e-6); a,b=np.searchsorted(mm,[t*(1-tolm*1e-6),t*(1+tolm*1e-6)])
        out[c]=any(abs(rr[i]-rt[c])<=tolr and ss[i]!=rowof[c]['pep'] for i in range(a,b))
    return out
WANT=set(drivers)|set(np.concatenate(M))|set(np.concatenate(M2)); tm3,tr2=3*sm,2*srt
print(f'--- (a) changing-species signal (mass within {tm3:.1f} ppm, RT within {tr2:.1f} min of prediction)')
A={}
for lab,mask,dm in ((f'a1 any theoretical {CH} peptide',isC,0),(f'a2 peptide of an identified {CH} protein',idc,0),('   placebo: other peptide of an identified human protein',idh,0),(f'   placebo: a2 with row mass +0.25 Da',idc,.25)):
    A[lab]=hits(mask,tm3,tr2,dm); report(lab,A[lab])
# identified changing-species rows whose isotope envelope overlaps in m/z and RT
order=np.argsort(rt); 
def overlap(src,tolrt=.3,ppm=10):
    src=np.array(sorted(src,key=lambda c:rt[c])); sr=rt[src]; smz=mass[src]/z[src]+1.00727646688; f=np.zeros(nc)
    for c in WANT:
        a,b=np.searchsorted(sr,[rt[c]-tolrt,rt[c]+tolrt]); m=mass[c]/z[c]+1.00727646688
        for k in range(a,b):
            if src[k]==c: continue
            dd=(smz[k]+np.arange(4)/z[src[k]]*1.00335)[:,None]-(m+np.arange(3)/z[c]*1.00335)[None]
            if (abs(dd)/m*1e6<ppm).any(): f[c]=1; break
    return f
report(f'a3 isotope envelope overlaps an identified {CH} row',overlap(chrows))
report('   placebo: overlaps an identified human row',overlap(ctl))
print('--- (b) identity transfer')
seen=d['obs']>=0; nrun=len(runs); fr=seen.mean(1)
report('b1 fraction of all runs with their own detected feature',fr,False)
report('b2 detected in at most a quarter of runs',fr<=.25)
report(f'b3 fraction detected in {hi}',seen[:,H].mean(1),False); report(f'b4 fraction detected in {lo}',seen[:,L].mean(1),False)
report(f'b5 detected in {hi} runs but in no {lo} run',seen[:,H].any(1)&~seen[:,L].any(1))
conds=sorted(set(des.values())); cs=np.array([[seen[:,[i for i,r in enumerate(runs) if des[r]==k]].any(1)] for k in conds])[:,0]; report('b6 detected in one condition only',cs.sum(0)==1)
report('b7 fraction of cells filled by match-between-runs',d['mbr'].mean(1),False)
print('--- (c) shared or conflicting identity')
def flag(fn): f=np.zeros(nc); [f.__setitem__(c,fn(c)) for c in WANT]; return f
memb={}; 
for g,m in d['groups'].items():
    for a in m: memb[a]=g
report('c1 peptide shared by several protein groups',flag(lambda c:len({memb.get(a,a) for a in rowof[c]['proteins']})>1))
report(f'c2 peptide also in a {CH} protein',flag(lambda c:CH in sp(rowof[c]['proteins'])))
# per-run searches: what the same detected feature was called, among proteins admitted in that run
want=WANT; ident=defaultdict(list)
for r,n in enumerate(runs):
    fid={int(d['obs'][c,r]):c for c in want if d['obs'][c,r]>=0}; base=study/'search/seed0'/n
    q={x['accession'] for x in csv.DictReader(open(base/'proteins.tsv'),delimiter='\t') if x['decoy']=='0' and float(x['q_value'])<=.01}
    with open(base/'evidence.tsv') as fh:
        h=fh.readline().rstrip('\n').split('\t'); a,b,dc,pz=(h.index(k) for k in ('feature_id','sequence','decoy','proteins'))
        for line in fh:
            t=line.rstrip('\n').split('\t'); c=fid.get(int(t[a]))
            if c is not None and t[dc]=='0' and any(p in q for p in t[pz].split(';')): ident[c].append((r,t[b],t[pz].split(';')))
same=np.full(nc,np.nan); chf=np.full(nc,np.nan); oth=np.full(nc,np.nan); any_=np.zeros(nc)
for c in want:
    x=ident[c]; any_[c]=bool(x)
    if x: same[c]=any(s==rowof[c]['pep'] for _,s,_ in x); chf[c]=any(sp(p)=={CH} for _,_,p in x); oth[c]=any(s!=rowof[c]['pep'] and 'HUMAN' in sp(p) for _,s,p in x)
report('c3 any per-run search identifies the feature',any_); report('c4 ... with the same peptide',same); report(f'c5 ... as a {CH} peptide in some run',chf); report('c6 ... as a different human peptide in some run',oth)
np.savez(HERE/f'{name}_flags.npz',drivers=drivers,a1=A[list(A)[0]],a2=A[list(A)[1]],a3=0,c5=chf,rfc=rfc)
f=lambda c:(A[list(A)[1]][c]>0)
print('driver log2FC with a2 hit',qq(rfc[drivers[A[list(A)[1]][drivers]>0]]),' without',qq(rfc[drivers[A[list(A)[1]][drivers]==0]]))
