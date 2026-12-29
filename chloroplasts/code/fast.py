# same measure as win.ident, compiled: identity of every 500-letter piece of S with the best matching place of G
import numpy as np; from numba import njit
T=np.full(256,4,np.uint8)
for i,c in enumerate('ACGT'): T[ord(c)]=i; T[ord(c.lower())]=i
def num(s): return T[np.frombuffer(s.encode(),np.uint8)]
@njit(cache=True)
def semi(q,t):
    n=len(t); p=np.zeros(n+1,np.int32); c=np.zeros(n+1,np.int32)
    for i in range(1,len(q)+1):
        c[0]=i; x=q[i-1]
        for j in range(1,n+1):
            d=p[j-1]+(1 if (x!=t[j-1] or x==4) else 0); u=p[j]+1; l=c[j-1]+1
            if u<d:d=u
            if l<d:d=l
            c[j]=d
        p,c=c,p
    return p.min()
@njit(cache=True)
def words(a,K):
    m=len(a)-K+1; o=np.zeros(m,np.int32); v=0; bad=0; M=(1<<(2*K))-1
    for i in range(len(a)):
        if a[i]==4: bad=K; x=0
        else: x=int(a[i])
        v=((v<<2)|x)&M
        if bad>0: bad-=1; ok=False
        else: ok=True
        if i>=K-1: o[i-K+1]=v if ok else -1
    return o
@njit(cache=True)
def table(w,K):
    st=np.zeros((1<<(2*K))+1,np.int32)
    for x in w:
        if x>=0: st[x+1]+=1
    st=np.cumsum(st); f=st.copy(); p=np.zeros(st[-1],np.int32)
    for i in range(len(w)):
        x=w[i]
        if x>=0: p[f[x]]=i; f[x]+=1
    return st,p
@njit(cache=True)
def run(s,ws,B0,s0,p0,B1,s1,p1,W,K):
    n=(len(s)-W)//W+1; out=np.zeros(n); nb=(len(B0)+W)//40+4
    for a in range(n):
        w=a*W; bn=0; bs=0; bd=0; c=np.zeros((2,nb),np.int32)
        for st in range(2):
            S_,P=(s0,p0) if st==0 else (s1,p1); h=c[st]
            for i in range(0,W-K+1,2):
                x=ws[w+i]
                if x<0: continue
                u,v=S_[x],S_[x+1]
                if v-u>60: v=u+60
                for q in range(u,v): h[(P[q]-i+W)//40]+=1
        best=np.zeros(4,np.int64); bv=0; top=1.0
        for _ in range(3):
            bn=0
            for st in range(2):
                for d in range(nb-1):
                    z=c[st,d]+c[st,d+1]
                    if z>bn: bn=z;bs=st;bd=d
            if bn<6: break
            t=B0 if bs==0 else B1; g=max(bd*40-W-50,0); e=semi(s[w:w+W],t[g:g+W+190])/W
            if e<top: top=e
            c[bs,max(bd-1,0):bd+3]=0
            if e<.03: break
        out[a]=1-top
    return out
class Genome:
    def __init__(s,g,K=9+2):
        a=num(g+g[:2000]); b=np.where(a<4,3-a,4).astype(np.uint8)[::-1].copy(); s.a=a;s.b=b;s.K=K; s.ta=table(words(a,K),K); s.tb=table(words(b,K),K)
def ident(S,G,W=500): a=num(S); return run(a,words(a,G.K),G.a,G.ta[0],G.ta[1],G.b,G.tb[0],G.tb[1],W,G.K)
