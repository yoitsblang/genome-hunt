import json,gzip,sys,time
import numpy as np, numba
from numba import njit,prange
from tax import *
numba.set_num_threads(4)
def load():
    R=[json.loads(l) for l in gzip.open('tall.jsonl.gz','rt')]; return R
def ids(R):
    T=[]
    for sp,a,un,L,c in R:
        t=tid(sp,True); l=line(t); g=l.get('genus') or (min([z for z in nam.get(sp.split()[0],[0])]) if sp.split()[0] in nam else 0); T.append((l.get('species') or t,g,l.get('family') or 0,l.get('order') or 0,l.get('class') or 0))
    return np.array(T,np.int64)
code=np.full(256,0,np.uint64)
for k,c in enumerate(b'ACGT'): code[c]=k
def pack(R,g):
    m=np.zeros((len(R),13),np.uint64); h=np.zeros(len(R),np.bool_)
    for i,r in enumerate(R):
        if g in r[4]:
            v=code[np.frombuffer(r[4][g][1].encode(),np.uint8)]; h[i]=True
            for w in range(13):
                p=v[w*32:(w+1)*32]; m[i,w]=int((p<<(np.arange(len(p),dtype=np.uint64)*np.uint64(2))).sum())
    return m,h
@njit(parallel=True,cache=True,fastmath=True)
def allv(m,h,T,D,W):
    n=len(m); A=np.uint64(0x5555555555555555); B=np.uint64(0x3333333333333333); C=np.uint64(0x0F0F0F0F0F0F0F0F); E=np.uint64(0x0101010101010101); u1=np.uint64(1); u2=np.uint64(2); u4=np.uint64(4); u56=np.uint64(56)
    for i in prange(n):
        if not h[i]: continue
        for j in range(n):
            if not h[j] or i==j: continue
            d=0
            for w in range(13):
                x=m[i,w]^m[j,w]; x=(x|(x>>u1))&A; x=(x&B)+((x>>u2)&B); x=(x+(x>>u4))&C; d+=(x*E)>>u56
            # categories: 0 same species, 1 same genus, 2 same family, 3 same order, 4 other
            if T[i,0]==T[j,0]: k=0
            elif T[i,1]==T[j,1] and T[i,1]>0: k=1
            elif T[i,2]==T[j,2] and T[i,2]>0: k=2
            elif T[i,3]==T[j,3] and T[i,3]>0: k=3
            else: k=4
            if d<D[i,k]: D[i,k]=d; W[i,k]=j
if __name__=='__main__':
    t0=time.time(); R=load(); T=ids(R); np.save('T.npy',T); print(len(R),'records; no family',int((T[:,2]==0).sum()),round(time.time()-t0),flush=True)
    for g in 'cb':
        m,h=pack(R,g); D=np.full((len(R),5),999,np.int32); W=np.full((len(R),5),-1,np.int32); print(g,int(h.sum()),round(time.time()-t0),flush=True); allv(m,h,T,D,W); np.savez(f'near_{g}.npz',D=D,W=W); print('done',round(time.time()-t0),flush=True)
