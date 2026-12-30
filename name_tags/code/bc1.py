# 1.88 million public barcodes (MIDORI2 GB274, unique) against the 5,855 project mitochondria: shared 21-letter words -> bhits.npz, bnames.json
import numpy as np,gzip,json,glob,re,time
from numba import njit
K=21; T=np.full(256,4,np.uint8)
for i,c in enumerate('acgt'): T[ord(c)]=i; T[ord(c.upper())]=i
@njit
def mix(x):
    x^=x>>np.uint64(33); x*=np.uint64(0xff51afd7ed558ccd); x^=x>>np.uint64(33); x*=np.uint64(0xc4ceb9fe1a85ec53); x^=x>>np.uint64(33); return x
@njit
def words(a,out):   # every 4th word (hash rule), canonical
    M=np.uint64(2**42-1); f=np.uint64(0); r=np.uint64(0); n=0; run=0
    for i in range(len(a)):
        b=a[i]
        if b>3: run=0; f=np.uint64(0); r=np.uint64(0); continue
        f=((f<<np.uint64(2))|np.uint64(b))&M; r=(r>>np.uint64(2))|(np.uint64(3-b)<<np.uint64(40)); run+=1
        if run>=21:
            h=mix(min(f,r))
            if (h>>np.uint64(62))==0: out[n]=h&np.uint64(2**32-1); n+=1
    return n
buf=np.zeros(80000,np.uint32); W=[];G=[];M=[]
for f in sorted(glob.glob('fa/mt_*.fa')):
    for e in open(f).read().split('>')[1:]:
        h,s=e.split('\n',1); s=re.sub(r'\s','',s); n=words(T[np.frombuffer(s.encode(),np.uint8)],buf); w=np.unique(buf[:n]); W.append(w.copy()); G.append(np.full(len(w),len(M),np.int32)); M.append(h.split(' ',1)[0])
W=np.concatenate(W); G=np.concatenate(G); o=np.argsort(W,kind='stable'); W=W[o]; G=G[o]; pre=np.searchsorted(W,np.arange(2**24+1,dtype=np.uint64)<<np.uint64(8)).astype(np.int64); print('index',len(W),len(M),flush=True)
@njit
def look(q,n,W,G,pre,C,tou):
    nt=0
    for k in range(n):
        h=q[k]; i=pre[h>>8]; e=pre[(h>>8)+1]
        while i<e and W[i]<h: i+=1
        while i<e and W[i]==h:
            g=G[i]
            if C[g]==0: tou[nt]=g; nt+=1
            C[g]+=1; i+=1
    return nt
@njit
def coll(C,tou,nt,n,hg,hs):
    m=0
    for k in range(nt):
        g=tou[k]
        if C[g]>=0.3*n and m<len(hg): hg[m]=g; hs[m]=C[g]/n; m+=1
        C[g]=0
    return m
C=np.zeros(len(M),np.int32); tou=np.zeros(len(M),np.int32); hg=np.zeros(len(M),np.int32); hs=np.zeros(len(M),np.float32); B=[];HG=[];HS=[]; names=[]; t0=time.time(); nb=0
look(np.zeros(1,np.uint32),1,W,G,pre,C,tou); C[:]=0
def recs():
    h=None; p=[]
    for l in gzip.open('midori_uniq.fa.gz','rt'):
        if l[0]=='>':
            if h: yield h,''.join(p)
            h=l[1:].strip(); p=[]
        else: p.append(l.strip())
    yield h,''.join(p)
for h,l in recs():
    nb+=1
    n=words(T[np.frombuffer(l.encode(),np.uint8)],buf)
    if n<40: continue
    nt=look(buf,n,W,G,pre,C,tou); m=coll(C,tou,nt,n,hg,hs)
    if m: B.append(np.full(m,len(names),np.int32)); HG.append(hg[:m].copy()); HS.append(hs[:m].copy()); names.append((h,l))
    if nb%400000==0: print(nb,len(names),round(time.time()-t0),'s',flush=True)
np.savez('bhits.npz',b=np.concatenate(B),g=np.concatenate(HG),s=np.concatenate(HS)); json.dump(dict(M=M,names=names),open('bnames.json','w')); print('done',nb,len(names),sum(len(x) for x in HG),round(time.time()-t0),'s')
