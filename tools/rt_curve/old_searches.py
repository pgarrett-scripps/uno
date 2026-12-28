import sys, pickle
from pathlib import Path
T=Path.home()/"Repos/uno-instruments/tools"
sys.path[:0]=[str(T/"feature_cut"),str(T/"instruments")]
import evaluate as V, harm as H, report as R, numpy as np
from concurrent.futures import ProcessPoolExecutor as P
E=Path.home()/"Repos/uno-next/experiments/feature_cut"
C=[f"TechAE_{g}0{i}" for g in "ABCDE" for i in range(1,6)]
def one(k):
    c,a,s,r=k
    if c=="B": return k,H.depths(a,*r,s)
    b=E/f"pxd030780/search/{a}/seed{s}/{r}" if c=="C" else V.at(a,s,r)
    try: x=V.load(b)
    except SystemExit: return k,None
    return k,dict(n=x["n"],depth=x["depth"],arath=x["arath"],own=[q for q,_,_ in x["own"]],at=x["at"])
keys=[("C",a,s,r) for a in("base","t100") for s in(0,1,2) for r in C]+[("A",a,s,r) for a in("base","t100") for s in(0,1,2) for r in V.RUNS]+[("B","base",s,(k,n)) for s in(0,1,2) for k in H.INPUTS for n in H.FILES]
if __name__=='__main__':
    with P(8) as p: d=dict(p.map(one,keys))
    pickle.dump(d,open('old.pkl','wb')); print(len(d),[k for k,v in d.items() if v is None])
