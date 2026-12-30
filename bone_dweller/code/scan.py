# which stretches of an animal mitochondrial genome read like bacteria?  python scan.py train | test | run
import numpy as np,gzip,glob,json,os,sys,time,random
from numba import njit
os.chdir('WORK'); K=7
T=np.full(256,4,np.uint8)
for i,c in enumerate(b'ACGT'): T[c]=i
for i,c in enumerate(b'acgt'): T[c]=i
def fa(f):
    h=None; s=[]
    with gzip.open(f,'rb') as g: d=g.read()
    for r in d.split(b'>')[1:]:
        i=r.find(b'\n'); yield r[:i].decode('utf8','replace'),T[np.frombuffer(r[i+1:].replace(b'\n',b'').replace(b'\r',b''),np.uint8)]
@njit(cache=True)
def cnt(s,C,k):
    m=(1<<(2*k))-1; w=0; n=0; r=0; sh=2*(k-1)
    for c in s:
        if c>3: n=0; continue
        w=((w<<2)|c)&m; r=(r>>2)|((3-c)<<sh); n+=1
        if n>=k: C[w]+=1; C[r]+=1
def model(C):
    C=C.astype(float).reshape(-1,4); p1=C.sum(0)/C.sum(); lo=C.sum(1,keepdims=True)
    # back-off to order 3
    o=np.zeros((64,4))
    for i in range(C.shape[0]): o[i&63]+=C[i]
    o=(o+4*p1)/(o.sum(1,keepdims=True)+4); P=(C+20*o[np.arange(C.shape[0])&63])/(lo+20); return np.log(P).ravel().astype(np.float32)
@njit(cache=True)
def segs(s,B,M,k,out,mx):
    # all best stretches (Kadane, restarted after each); per letter log-odds capped
    m=(1<<(2*k))-1; w=0; n=0; cur=0.; st=0; best=0.; be=0; no=0; L=len(s)
    for i in range(L):
        c=s[i]
        if c>3: n=0; x=-0.05
        else:
            w=((w<<2)|c)&m; n+=1; x=B[w]-M[w]-0.03 if n>=k else -0.03
        if x<-3: x=-3.
        if x>3: x=3.
        cur+=x
        if cur>best: best=cur; be=i+1
        if cur<=0 or best-cur>25 or i==L-1:
            if best>15 and no<mx: out[no,0]=best; out[no,1]=st; out[no,2]=be; no+=1
            cur=0.; best=0.; st=i+1
    return no
gcf=lambda s:(((s==1)|(s==2)).sum()/max(1,(s<4).sum()))
def train():
    L=json.load(open('bac/list.json')); acc=sorted(L); random.Random(1).shuffle(acc); hold=set(acc[:20]); json.dump(sorted(hold),open('hold.json','w'))
    CB=np.zeros((3,4**K),np.int64); 
    for a in acc[20:]:
        for h,s in fa(f'bac/{a}.fna.gz'):
            if len(s)<20000: continue
            g=gcf(s); cnt(s[:3000000],CB[0 if g<.45 else 1 if g<.6 else 2],K)
    CM=np.zeros((4,4**K),np.int64); n=0
    for f in sorted(glob.glob('all/*.fa.gz')):
        for h,s in fa(f):
            if not h.startswith('NC_') or hash(h[:11])%1: continue
            g=gcf(s); cnt(s,CM[0 if g<.25 else 1 if g<.35 else 2 if g<.42 else 3],K); n+=1
    print('mito genomes for training',n,CM.sum(1),CB.sum(1)); np.savez('model.npz',B=np.array([model(c) for c in CB]),M=np.array([model(c) for c in CM]))
def load():
    z=np.load('model.npz'); return z['B'],z['M']
out=np.zeros((400,3))
def score(s,B,M):
    g=gcf(s); R=[]
    j=0 if g<.25 else 1 if g<.35 else 2 if g<.42 else 3
    for b in range(3):
        n=segs(s,B[b],M[j],K,out,400); R+=[(float(out[i,0]),int(out[i,1]),int(out[i,2]),b) for i in range(n)]
    R.sort(reverse=True); keep=[]
    for r in R:
        if all(r[2]<=k[1] or r[1]>=k[2] for k in keep): keep.append(r)
    return g,keep
if __name__=='__main__':
    if sys.argv[1]=='train': train()
    B,M=load()
    if sys.argv[1] in('train','test'):
        rng=np.random.default_rng(3); G=[]
        for f in sorted(glob.glob('all/*.fa.gz'))[::9]:
            for h,s in fa(f):
                if len(s)<15000 or 'UNVERIFIED' in h: continue
                G.append((h,s))
        G=[G[i] for i in rng.choice(len(G),min(3000,len(G)),False)]
        real=[max([r[0] for r in score(s,B,M)[1]]+[0]) for h,s in G]; print('real genomes: best score quantiles 50/90/95/99/99.9',np.round(np.quantile(real,[.5,.9,.95,.99,.999]),1))
        H=[s for a in json.load(open('hold.json')) for h,s in fa(f'bac/{a}.fna.gz') if len(s)>20000]
        for ln in (150,200,300,500,1000):
            sc=[]
            for h,s in G[:500]:
                b=H[rng.integers(len(H))]; p=rng.integers(len(b)-ln); q=rng.integers(1000,len(s)-1000); t=np.concatenate([s[:q],b[p:p+ln],s[q:]]); r=[x for x in score(t,B,M)[1] if x[1]<q+ln and x[2]>q]; sc.append(max([x[0] for x in r]+[0]))
            print('planted',ln,'found above 30/40/60/80:',[round(float(np.mean(np.array(sc)>t)),2) for t in (30,40,60,80)],flush=True)
        print('real above 30/40/60/80',[round(float(np.mean(np.array(real)>t)),4) for t in (30,40,60,80)])
