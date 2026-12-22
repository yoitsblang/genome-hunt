"""Blind genetic-code inference. Profiles are built with every codon known to vary masked;
query genomes are aligned under the standard code with stops/variable codons as X."""
import pickle,numpy as np,collections as C,time,sys,os
os.environ.setdefault('NUMBA_NUM_THREADS','6')
import numba as nb
from numba import njit,prange
t0=time.time()
AA='ARNDCQEGHILKMFPSTWYV'
B62="""4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4"""
B=np.array([[int(x) for x in l.split()] for l in B62.split('\n')],float); assert (B==B.T).all() and B.shape==(20,20)
NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]
STD='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
A2=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20],np.int16)
MASK=['TGA','ATA','AGA','AGG','AAA','TAA','TAG']
A2m=A2.copy()
for c in MASK: A2m[COD.index(c)]=20
A2q=A2.copy()
for c in ['TGA','ATA','AGA','AGG','AAA','CTT','CTC','CTA','CTG','TAA','TAG']: A2q[COD.index(c)]=20
G,F=pickle.load(open('work/data/mito_codons.pkl','rb'))
for g in G: g['tax']=(g['tax']+['?']*6) if len(g['tax'])<6 else g['tax']
@njit(cache=True)
def align(S,q,go,ge,out):
    # S: L x 21 score; q aa idx; semi-global with free end gaps; out[i]=profile column or -1
    n=len(q); L=S.shape[0]; NI=-1e9
    H=np.zeros((n+1,L+1),np.float32); E=np.full((n+1,L+1),NI,np.float32); Fm=np.full((n+1,L+1),NI,np.float32)
    for i in range(1,n+1):
        for j in range(1,L+1):
            E[i,j]=max(H[i,j-1]-go,E[i,j-1]-ge); Fm[i,j]=max(H[i-1,j]-go,Fm[i-1,j]-ge)
            H[i,j]=max(H[i-1,j-1]+S[j-1,q[i-1]],E[i,j],Fm[i,j])
    bi=n; bj=L; b=NI
    for j in range(L+1):
        if H[n,j]>b: b=H[n,j]; bi=n; bj=j
    for i in range(n+1):
        if H[i,L]>b: b=H[i,L]; bi=i; bj=L
    out[:]=-1; i=bi; j=bj; st=0
    while i>0 and j>0:
        if st==0:
            if H[i,j]==E[i,j]: st=1
            elif H[i,j]==Fm[i,j]: st=2
            else: out[i-1]=j-1; i-=1; j-=1
        elif st==1:
            if E[i,j]==H[i,j-1]-np.float32(go): st=0
            j-=1
        else:
            if Fm[i,j]==H[i-1,j]-np.float32(go): st=0
            i-=1
    return b
@njit(parallel=True,cache=True)
def alignall(S,qs,off,go,ge,cols,sc):
    for k in prange(len(off)-1):
        a,b=off[k],off[k+1]; sc[k]=align(S,qs[a:b],go,ge,cols[a:b])
def flat(L): 
    off=np.zeros(len(L)+1,np.int64); off[1:]=np.cumsum([len(x) for x in L]); return np.concatenate(L),off
grp=[' > '.join(g['tax'][1:5]) for g in G]; big=[' > '.join(g['tax'][1:3]) for g in G]
rng=np.random.default_rng(1)
BG=np.array([.07,.03,.04,.03,.012,.025,.03,.065,.025,.085,.15,.03,.05,.08,.045,.085,.06,.022,.04,.065]); BG/=BG.sum()
EB=np.exp(0.3176*B)*BG[None,:]; EB/=EB.sum(1,keepdims=True)
def profile(cnt,A):
    N=cnt.sum(1,keepdims=True); f=np.where(N>0,cnt/np.maximum(N,1e-9),BG)
    return (cnt+A*(f@EB))/(N+A)
def smat(p): 
    S=np.zeros((len(p),21),np.float32); S[:,:20]=2*np.log2(p/BG); return S
res={}
ONLY=sys.argv[1].split(',')
for f,v in F.items():
    if f not in ONLY: continue
    seqs=v['seqs']; idx=np.array(v['idx']); by=C.defaultdict(list)
    for k,i in enumerate(idx): by[grp[i]].append(k)
    lens=np.array([len(s) for s in seqs])
    seeds=[k for g in by.values() for k in rng.permutation(g)[:5]]
    ref=[k for k in range(len(seqs)) if G[idx[k]]['tax'][1] in('Discoba','Viridiplantae','Malawimonada','Glaucocystophyceae')] or seeds
    r0=sorted(ref,key=lambda k:lens[k])[len(ref)//2]
    q=A2m[np.minimum(seqs[r0],64)]; L=len(q); cnt=np.zeros((L,20))
    for j,a in enumerate(q):
        if a<20: cnt[j,a]=1
    p=profile(cnt,3.0)
    n2=C.Counter(big[idx[k]] for k in seeds); w=np.array([1/n2[big[idx[k]]]**.7 for k in seeds])
    qs,off=flat([A2m[s] for s in [seqs[k] for k in seeds]])
    for it in range(4):
        cols=np.empty(len(qs),np.int64); sc=np.zeros(len(seeds)); alignall(smat(p),qs,off,12.0,1.0,cols,sc)
        ww=np.repeat(w,np.diff(off)); ok=(cols>=0)&(qs<20)&np.repeat(sc>30,np.diff(off))
        cnt=np.zeros((L,20)); np.add.at(cnt,(cols[ok],qs[ok]),ww[ok]); p=profile(cnt,2.0)
    qs,off=flat([A2q[s] for s in seqs]); cols=np.empty(len(qs),np.int64); sc=np.zeros(len(seqs)); alignall(smat(p),qs,off,12.0,1.0,cols,sc)
    cs=np.concatenate(seqs); gi=np.repeat(idx,np.diff(off))
    info=(p*np.log2(p/BG)).sum(1)
    res[f]=dict(p=p,cnt=cnt,cols=cols,cod=cs,gi=gi,off=off,idx=idx,sc=sc,info=info)
    print(f,'L',L,'seeds',len(seeds),'n',len(seqs),'median score',round(float(np.median(sc))),'low-scoring',int((sc<30).sum()),'info',round(float(info.mean()),2),round(time.time()-t0),'s',flush=True)
pickle.dump(res,open('work/data/mito_aln_%s.pkl'%sys.argv[2]+'','wb'),4)
