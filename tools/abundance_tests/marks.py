"""Chance of failing the PXD030780 marks (lead note 2026-12-23), estimated on development files."""
import sys; sys.dont_write_bytecode=True; import evaluate as E,numpy as np
from collections import defaultdict
K=E.K; amt={'ionstar':dict(A=1,B=1.5,C=2,D=2.5,E=3),'validation':dict(yeast3p3=1,yeast5=1.5,yeast10=3)}
rng=np.random.default_rng(0); pool=defaultdict(lambda:[0,0,0,0])
for key in ['ionstar','ionstar1','ionstar2','validation','validation1','validation2']:
    d=E.development(key); a=amt[key.rstrip('12')]; n=len(d['Y']); W={};T={}; R=[]
    for lo,hi in d['contrasts']:
        r=round(a[hi]/a[lo],2); R.append(r); row=[]
        for arm,l in(('1 welch',0),('2 moderated',E.LFC)):
            i,e,p=E.run_arm(arm,d,d['cond'],d['cond'][lo],d['cond'][hi],l); c=K.Q.bh(p)<=.05; s=d['species'][i]
            h=np.zeros(n);t=np.zeros(n); h[i]=c&(s=='HUMAN'); t[i]=c&(s!='HUMAN')&(e>0); (W if l==0 else T)[lo,hi]=(h,t,np.bincount(i,c,n))
            row+=[t.sum()]
            m=(s!='HUMAN'); 
        q=pool[key.rstrip('12'),r]; q[0]+=row[0];q[1]+=row[1];q[2]+=m.sum()
    def st(X,k,keep=None): return sum(X[c][k] for c,r in zip(d['contrasts'],R) if keep is None or r>=keep)
    hw,ht,nw,nt=st(W,0),st(T,0),st(W,2),st(T,2); tw,tt=st(W,1,1.5),st(T,1,1.5)
    B=[]
    for _ in range(4000):
        w=np.bincount(rng.integers(n,size=n),minlength=n); B.append([(ht@w/(nt@w)),(ht@w/(nt@w))/max(hw@w/(nw@w),1e-9),tt@w/(tw@w)])
    B=np.array(B); print(f'{key}: Welch human {hw.sum():.0f}, m1 {ht.sum()/nt.sum():.1%} P(pass) {np.mean(B[:,0]<=.05):.0%}; m2 ratio {ht.sum()/nt.sum()/(hw.sum()/nw.sum()):.2f} 95% {np.percentile(B[:,1],2.5):.2f}-{np.percentile(B[:,1],97.5):.2f}; m3 {tt.sum()/tw.sum():.3f} 95% {np.percentile(B[:,2],2.5):.3f}-{np.percentile(B[:,2],97.5):.3f}, P(pass) {np.mean(B[:,2]>=.85):.0%}')
print('retention treat/Welch by true ratio, three seeds pooled (tested changing groups; Welch and treat recall)')
for (k,r),(w,t,m,_) in sorted(pool.items()): print(f'  {k} {r}: Welch {w:.0f} treat {t:.0f} = {t/max(w,1):.3f}; recall {w/m:.0%} / {t/m:.0%}')
