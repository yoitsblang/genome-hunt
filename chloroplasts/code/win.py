# identity of every 500-letter piece of one genome with other genomes: py win.py S A B ... (accessions) -> list
import sys,os,re,time,urllib.request,json,numpy as np; from numba import njit
def get(a):
    p=f'gb/{a}.fa'
    if not os.path.exists(p) or os.path.getsize(p)<1000: open(p,'wb').write(urllib.request.urlopen(urllib.request.Request(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={a}&rettype=fasta&retmode=text',headers={'User-Agent':'research script'}),timeout=90).read()); time.sleep(.4)
    t=open(p).read().split('\n',1); return t[0],re.sub(r'\s','',t[1]).upper()
C=str.maketrans('ACGT','TGCA')
def enc(s): return np.frombuffer(s.encode(),np.uint8)
@njit(cache=True)
def semi(q,t,bw):   # edit distance of q inside t (free ends in t)
    n=len(t); p=np.zeros(n+1,np.int32); c=np.zeros(n+1,np.int32)
    for i in range(1,len(q)+1):
        c[0]=i
        for j in range(1,n+1):
            d=p[j-1]+(q[i-1]!=t[j-1]); u=p[j]+1; l=c[j-1]+1
            if u<d:d=u
            if l<d:d=l
            c[j]=d
        p,c=c,p
    return p.min()
def ident(S,G,W=500,K=12):
    both=[G+G[:2000]]; both.append(both[0].translate(C)[::-1]); ix=[]
    for g in both:
        d={}
        for i in range(len(g)-K+1): d.setdefault(g[i:i+K],[]).append(i)
        ix.append(d)
    out=[]
    for w in range(0,len(S)-W+1,W):
        q=S[w:w+W]; best=(0,0,0)
        for s in (0,1):
            h={}
            for i in range(0,W-K+1,2):
                for p in ix[s].get(q[i:i+K],())[:50] if q[i:i+K] in ix[s] else (): h[(p-i)//40]=h.get((p-i)//40,0)+1
            for d,n in sorted(h.items(),key=lambda x:-x[1])[:3]:
                n2=n+h.get(d+1,0)
                if n2>best[0]: best=(n2,s,d*40)
        if best[0]<6: out.append(0.); continue
        a=max(best[2]-60,0); t=both[best[1]][a:a+W+160]; out.append(1-semi(enc(q),enc(t),0)/W)
    return np.array(out)
if __name__=='__main__':
    h,S=get(sys.argv[1]); print(h[:110],len(S)); O=[]
    for a in sys.argv[2:]: hh,G=get(a); O.append(ident(S,G)); print(chr(65+len(O)-1),hh[:100],len(G),'median %.3f'%np.median(O[-1]),flush=True)
    O=np.array(O); np.save(f'gb/{sys.argv[1]}.npy',O)
    for i in range(0,O.shape[1],4): print('%6d'%(i*500),' '.join('%5.1f'%(100*x) for x in O[:,i:i+4].mean(1)))
