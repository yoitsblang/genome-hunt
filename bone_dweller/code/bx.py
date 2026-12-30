# small local blastx: python bx.py <in.fa> <out.json>   (bacterial proteins of 103 genomes + animal mitochondrial proteins)
import numpy as np,gzip,glob,json,os,sys,time,re
from numba import njit
os.chdir('WORK'); AA='ARNDCQEGHILKMFPSTWYV'
L=[l for l in open('WORK') if l[0]!='#']; hd=L[0].split(); S=np.full((21,21),-6,np.int32)
for l in L[1:]:
    p=l.split()
    if p[0] in AA:
        for h,v in zip(hd,p[1:]):
            if h in AA: S[AA.index(p[0]),AA.index(h)]=int(v)
X=np.full(256,20,np.uint8)
for i,c in enumerate(AA): X[ord(c)]=i
def build():
    parts=[]; names=[]; st=[]; pos=0; kind=[]
    G=json.load(open('bac/list.json'))
    for f in sorted(glob.glob('bac/*.faa.gz')):
        a=os.path.basename(f)[:-7]
        for r in gzip.open(f,'rt').read().split('>')[1:]:
            i=r.find('\n'); s=X[np.frombuffer(r[i+1:].replace('\n','').encode(),np.uint8)]; parts+=[s,np.array([20],np.uint8)]; st.append(pos); pos+=len(s)+1; names.append(r[:i][:90]+' | '+G[a][0]); kind.append(0)
    n=0
    for l in gzip.open('WORK','rt',encoding='utf8').read().split('\n//')[::5]:
        if 'Metazoa' not in l: continue
        o=re.search(r'ORGANISM\s+(.*)',l)[1]
        for m in re.finditer(r'/translation="([^"]*)"',l):
            s=X[np.frombuffer(re.sub(r'\s','',m[1]).encode(),np.uint8)]; parts+=[s,np.array([20],np.uint8)]; st.append(pos); pos+=len(s)+1; names.append('mt | '+o); kind.append(1); n+=1
    D=np.concatenate(parts); print(len(names),'proteins',n,'mitochondrial',len(D),'aa',flush=True)
    np.savez('bxdb.npz',D=D,st=np.array(st,np.int64),kind=np.array(kind,np.uint8)); json.dump(names,open('bxnames.json','w'))
@njit(cache=True)
def index(D,k):
    n=len(D); N=20**k; off=np.zeros(N+1,np.int64); w=0
    code=np.full(n,-1,np.int32)
    for i in range(n-k+1):
        w=0; ok=True
        for j in range(k):
            c=D[i+j]
            if c>19: ok=False; break
            w=w*20+c
        if ok: code[i]=w; off[w+1]+=1
    for i in range(N): off[i+1]+=off[i]
    P=np.empty(off[N],np.int32); cur=off.copy()
    for i in range(n):
        c=code[i]
        if c>=0: P[cur[c]]=i; cur[c]+=1
    return off,P
@njit(cache=True)
def search(q,D,off,P,k,S,split,best):
    # best[0]=bacteria, best[1]=mitochondria : score,qs,qe,ds
    last={0:0}; last.clear(); L=len(q)
    for i in range(L-k+1):
        w=0; ok=True
        for j in range(k):
            c=q[i+j]
            if c>19: ok=False; break
            w=w*20+c
        if not ok: continue
        for z in range(off[w],off[w+1]):
            d=P[z]; dg=d-i
            if dg in last and last[dg]>i: continue
            sc=0
            for j in range(k): sc+=S[q[i+j],D[d+j]]
            b=sc; a=i+k; e=d+k; m=sc; re_=a
            while a<L and e<len(D) and D[e]<20:
                m+=S[q[a],D[e]]; a+=1; e+=1
                if m>b: b=m; re_=a
                if m<b-20: break
            a=i-1; e=d-1; m=b; rs=i
            while a>=0 and e>=0 and D[e]<20:
                m+=S[q[a],D[e]]
                if m>b: b=m; rs=a
                a-=1; e-=1
                if m<b-20: break
            if b>45: last[dg]=re_
            t=0 if d<split else 1
            if b>best[t,0]: best[t,0]=b; best[t,1]=rs; best[t,2]=re_; best[t,3]=d-i+rs
B3={}
for i,a in enumerate('TCAG'):
    for j,b in enumerate('TCAG'):
        for l,c in enumerate('TCAG'): B3[a+b+c]='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+l]
def tr(s): return X[np.frombuffer(''.join(B3.get(s[i:i+3],'*') for i in range(0,len(s)-2,3)).encode(),np.uint8)]
rc=lambda s:s[::-1].translate(str.maketrans('ACGT','TGCA'))
def run(Q,cb=None):
    if not os.path.exists('bxdb.npz'): build()
    z=np.load('bxdb.npz'); D=z['D']; st=z['st']; kd=z['kind']; N=json.load(open('bxnames.json')); split=int(st[np.argmax(kd==1)]); off,P=index(D,5); out={}; bit=lambda s:(0.318*s+2.01)/0.6931
    for n,s in Q:
        best=np.zeros((2,4),np.int64); fr=[0,0]
        for f in range(6):
            t=(s if f<3 else rc(s))[f%3:]; b0=best.copy(); search(tr(t),D,off,P,5,S,split,best)
            for x in(0,1):
                if best[x,0]>b0[x,0]: fr[x]=f
        r=[]
        for x in(0,1):
            j=int(np.searchsorted(st,best[x,3],side='right')-1); a,b=int(best[x,1]),int(best[x,2]); q=tr((s if fr[x]<3 else rc(s))[fr[x]%3:])[a:b]; d=D[best[x,3]:best[x,3]+b-a]; r.append((round(bit(best[x,0]),1) if best[x,0] else 0,b-a,round(float((q==d).mean()),2) if b>a else 0,N[j] if best[x,0] else '',fr[x],a,b))
        out[n]=r
    return out
if __name__=='__main__':
    Q=[(r.split('\n')[0].strip(),''.join(r.split('\n')[1:])) for r in open(sys.argv[1]).read().split('>')[1:]]; t=time.time(); o=run(Q); json.dump(o,open(sys.argv[2],'w')); print(len(o),round(time.time()-t),'s')
