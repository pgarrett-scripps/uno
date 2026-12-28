"""chance that a mark fails when the new engine is exactly as good as the old one: new seeds drawn around the old three (log-normal, spread pooled within a group)"""
import pickle, numpy as np, sys
from pathlib import Path
T=Path.home()/"Repos/uno-instruments/tools"
sys.path[:0]=[str(T/"feature_cut"),str(T/"instruments")]
import harm as H, evaluate as V, report as R
d=pickle.load(open("old.pkl","rb")); S=(0,1,2); rng=np.random.default_rng(1); N=20000
STEP=["TechAE_"+x for x in("D01","A05","E04","B04","C02","C04")]
C19=[r for r in [f"TechAE_{g}0{i}" for g in "ABCDE" for i in range(1,6)] if r not in STEP]
U=[(k,n) for k in H.INPUTS for n in H.FILES]; load=lambda u:H.FILES[u[1]]["load"]
def draw(old):   # units x 3 -> N x units ratio of seed medians
    y=np.log(np.where(old>0,old,np.nan)); m=np.nanmean(y,1); k=(old>0).sum(1)
    s=np.sqrt(np.nansum((y-m[:,None])**2)/ (k-1).sum())
    mu=m+rng.normal(size=(N,len(m)))*s/np.sqrt(k)
    new=np.exp(mu[...,None]+rng.normal(size=(N,len(m),3))*s)
    return np.median(new,-1)/np.median(old,1), s
A=lambda c,a,k,rs:np.array([[d[c,a,s,r][k] for s in S] for r in rs],float)
out={}
for name,c,a,rs in(("t100 C19","C","t100",C19),("t100 A","A","t100",V.RUNS),("base A","A","base",V.RUNS)):
    for k in("n","depth"):
        r,s=draw(A(c,a,k,rs)); f=np.median(r,1)<.97; out[name,k]=f; print(f"{name:9} {k:5} under 0.97: {f.mean():.1%} (search sd {s:.1%})")
gs=list(dict.fromkeys(map(load,U)))
for lv in(.02,.05):
    parts={}; allr=np.zeros((N,len(U)))
    for g in gs:
        i=[j for j,u in enumerate(U) if load(u)==g]; r,s=draw(A("B","base",lv,[U[j] for j in i])); allr[:,i]=r; parts[g]=(np.median(r,1)<.95,s)
    f=np.median(allr,1)<.98; print(f"B depth {lv:.0%} ALL under 0.98: {f.mean():.1%}")
    out["B",lv]=f
    if lv==.05:
        for g,(x,s) in parts.items(): print(f"   load {g:9} under 0.95: {x.mean():.1%} (search sd {s:.1%})"); out["B",g]=x
        fa=[j for j,u in enumerate(U) if "faims" in u[1]]
        r,s=draw(A("B","base",.05,[U[j] for j in fa])); x=(r<.95).any(1); print(f"   FAIMS either arm under 0.95: {x.mean():.1%} (sd {s:.1%})"); out["faims"]=x
f=H.INP["n_human"]/H.INP["n_yeast"]
e=np.array([sum(d['B','base',s,u]['yeast'] for u in U)*f/sum(d['B','base',s,u]['human'] for u in U) for s in S])
def est(v,lim):
    y=np.log(v); s=y.std(ddof=1); mu=y.mean()+rng.normal(size=N)*s/3**.5; return np.median(np.exp(mu[:,None]+rng.normal(size=(N,3))*s),1)>lim
x=est(e,1.1*np.median(e)); out["B est"]=x; print(f"B estimate above 1.10 x old: {x.mean():.1%}")
for c,a,rs in(("C","base",C19),("C","t100",C19),("A","base",V.RUNS),("A","t100",V.RUNS)):
    v=np.array([R.estimate([k for r in rs for k in d[c,a,s,r]["own"]])[0] for s in S]); x=est(v,.015); out[c,a,"est"]=x; print(f"{c} {a} estimate above 1.5%: {x.mean():.1%}")
print(f"any of these marks fails although nothing changed (treated as independent): {1-np.prod([1-x.mean() for x in out.values()]):.0%}")
# base C19: badness redrawn within each run at its old rate, scaled so that one third of the bad ones remain
R0={r:max(d["C",a,s,r]["n"] for a in("base","t100") for s in S) for r in C19}
bad=np.array([[d["C","base",s,r]["n"]<R0[r]/2 for s in S] for r in C19])
print("bad old",bad.sum(),"good old",(~bad).sum())
for left in(3,5,7,9):
    p=(bad.sum(1)+.5)/4; p=p*left/(3*p.sum()); new=rng.random((N,19,3))<p[:,None]; sp=(new&~bad).sum((1,2))
    ind=rng.binomial((~bad).sum(),left/57,N)
    print(f"{left} bad expected: spoiled mean {sp.mean():.1f}, over 2 in {np.mean(sp>2):.0%} (bad stays with its run); {np.mean(ind>2):.0%} (bad falls anywhere); over 4: {np.mean(sp>4):.0%}, {np.mean(ind>4):.0%}")
for p in(.01,.02,.04): print(f"t100 true bad rate {p:.0%}: at least one of 57 bad {1-(1-p)**57:.0%}, over 2 {np.mean(rng.binomial(57,p,N)>2):.0%}")
