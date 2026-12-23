"""Can peptides carry a q-value? Archived IonStar single-run searches; yeast is absent."""
import csv,sys,glob,os,numpy as np
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
A=os.path.expanduser('~/Data/uno_lfq_paper_20260916/development/fixed_digest/ionstar.tsv')
def sp(p): 
    s={x for x in('HUMAN','YEAST','ECOLI') if '_'+x in p}; return next(iter(s)) if len(s)==1 else 'mixed'
def qv(dec):
    t=np.cumsum(~dec); d=np.cumsum(dec); return np.minimum(np.minimum.accumulate(((d+1)/np.maximum(t,1))[::-1])[::-1],1)
def one(f):
    r=list(csv.DictReader(open(f),delimiter='\t')); dec=np.array([x['decoy']=='1' for x in r]); ml=np.array([float(x['ml']) for x in r]); dev=np.array([float(x['deviation']) for x in r]); s=np.array([sp(x['proteins']) for x in r])
    pf=os.path.join(os.path.dirname(f),'proteins.tsv'); P={(x['decoy']=='1',x['accession']):(float(x['binomial_score']),float(x['q_value'])) for x in csv.DictReader(open(pf),delimiter='\t')}
    best=[max((P.get((bool(d),a),(0,1)) for a in x['proteins'].split(';')),key=lambda v:v[0]) for x,d in zip(r,dec)]; ps=np.array([b[0] for b in best]); pq=np.array([b[1] for b in best])
    out={}
    for name,v in (('classifier score',ml),('minus deviation',-dev),('classifier, protein in list',np.where(ps>0,ml+10,ml)),('protein score, then classifier',ps+ml*1e-3)):
        o=np.lexsort((~dec,-v)); q=qv(dec[o]); so=s[o]; d=dec[o]
        for c in (.01,.05,.1,.2):
            k=(q<=c)&~d; out[name,c]=(k.sum(),(so[k]=='YEAST').sum(),(so[k]=='ECOLI').sum())
    conf=(~dec)&(pq<=.01); out['conf']=(conf.sum(),)
    r_=np.argsort(np.argsort(ml))/len(ml); n1,n0=(~dec).sum(),dec.sum(); rk=np.argsort(np.argsort(ml))+1
    out['auc']=((rk[~dec].sum()-n1*(n1+1)/2)/(n1*n0),); yy=(s=='YEAST')&~dec
    out['n']=(n1,n0,yy.sum()); out['auc_conf_vs_decoy']=((np.searchsorted(np.sort(ml[dec]),ml[conf]).mean())/n0,)
    # score distribution of peptides of confident proteins against decoys, and against yeast
    cuts=np.quantile(ml,[.5,.65,.8,.9,.95,.98]); out['tail']=tuple(((ml[conf]>=c).mean(),(ml[dec]>=c).mean(),(ml[yy]>=c).mean()) for c in cuts)
    return f,out
if __name__=='__main__':
    n=Counter(); 
    for l in open(A):
        n[sp(l.rstrip('\n').split('\t')[-1])]+=1
    ratio=(sum(n.values())-n['YEAST'])/n['YEAST']; print('theoretical peptides',dict(n),'others per yeast peptide',round(ratio,2))
    F=[l.strip() for l in open(sys.argv[1])]
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,F))
    g=lambda k:np.array([o[k] for _,o in R],float)
    print(len(R),'searches; median scored targets, decoys, yeast',np.median(g('n'),0),'AUC target v decoy',np.median(g('auc')).round(3),'; peptides of 1% proteins v decoys',np.median(g('auc_conf_vs_decoy')).round(3),'; peptides mapped to 1% proteins',np.median(g('conf')))
    for name in ('classifier score','minus deviation','classifier, protein in list','protein score, then classifier'):
        for c in (.01,.05,.1,.2):
            v=g((name,c)); print(f'{name:32s} q<={c:.0%}: median accepted {np.median(v[:,0]):7.0f}, yeast {np.median(v[:,1]):5.0f}, pooled entrapment estimate {v[:,1].sum()*(1+ratio)/max(1,v[:,0].sum()):.1%}')
    print('share above a score cut (peptides of 1% proteins, decoys, yeast):',np.median(np.array([o['tail'] for _,o in R]),0).round(3).tolist())
