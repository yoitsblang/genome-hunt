import numpy as np,numba as nb
T=np.full(256,4,np.uint8)
for i,c in enumerate(b'ACGT'): T[c]=i
def e(s): return T[np.frombuffer(s.encode(),np.uint8)]
@nb.njit(cache=True)
def band(q,t,W=40):
    n=len(q); m=len(t); NEG=-10**6
    prev=np.full(2*W+1,NEG,np.int32); pm=np.zeros(2*W+1,np.int32); pl=np.zeros(2*W+1,np.int32)
    cur=np.empty(2*W+1,np.int32); cm=np.empty(2*W+1,np.int32); cl=np.empty(2*W+1,np.int32)
    prev[W]=0
    bs=0; bm=0; bl=0
    for i in range(1,n+1):
        for d in range(2*W+1):
            cur[d]=NEG; cm[d]=0; cl[d]=0
        for d in range(2*W+1):
            j=i-W+d
            if j<1 or j>m: continue
            # diagonal
            s=NEG; mm=0; ll=0
            if prev[d]>NEG//2:
                sc=prev[d]+(2 if q[i-1]==t[j-1] and q[i-1]<4 else -3)
                s=sc; mm=pm[d]+(1 if q[i-1]==t[j-1] and q[i-1]<4 else 0); ll=pl[d]+1
            if d>0 and prev[d-1]>NEG//2 and prev[d-1]-5>s:   # gap in t
                s=prev[d-1]-5; mm=pm[d-1]; ll=pl[d-1]+1
            if d<2*W and cur[d+1]>NEG//2 and cur[d+1]-5>s:   # gap in q
                s=cur[d+1]-5; mm=cm[d+1]; ll=cl[d+1]+1
            if s<0: s=0; mm=0; ll=0
            cur[d]=s; cm[d]=mm; cl[d]=ll
            if s>bs: bs=s; bm=mm; bl=ll
        for d in range(2*W+1):
            prev[d]=cur[d]; pm[d]=cm[d]; pl[d]=cl[d]
    return bs,bm,bl
def ident(a,b,W=40):
    s,m,l=band(e(a),e(b),W)
    return (m/l if l else 0.0), l
