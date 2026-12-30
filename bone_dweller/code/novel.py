# every stretch of an animal mitochondrial genome whose 18-letter words occur in no other genus
import sys; sys.argv=['x','run']
from scan import *
import rel, collections
from rel import tid,up,sci
K2=18; NB=1<<33
@njit(cache=True)
def wpos(s,k,W):
    m=(1<<(2*k))-1; w=0; r=0; n=0; sh=2*(k-1); c0=0
    for i in range(len(s)):
        c=s[i]; W[i]=-1
        if c>3: n=0; continue
        w=((w<<2)|c)&m; r=(r>>2)|((3-c)<<sh); n+=1
        if n>=k: W[i]=min(w,r); c0+=1
    return c0
@njit(cache=True)
def add(U,A,B):
    for v in U:
        h=((v*0x9E3779B97F4A7C1)>>7)&0x1FFFFFFFF; b=np.uint8(1<<(h&7)); j=h>>3
        if A[j]&b: B[j]|=b
        else: A[j]|=b
@njit(cache=True)
def runs(W,n,B,out,mx,minl,k):
    # maximal scoring stretches: word shared with another genus -> -4, not shared -> +0.35
    no=0; cur=0.; best=0.; st=0; be=0; sh=0; tot=0
    for i in range(n+1):
        if i<n:
            v=W[i]
            if v<0: x=0.
            else:
                h=((v*0x9E3779B97F4A7C1)>>7)&0x1FFFFFFFF; hit=(B[h>>3]>>(h&7))&1; tot+=1; sh+=hit; x=-4. if hit else 0.35
        else: x=-1e9
        cur+=x
        if cur>best: best=cur; be=i+1
        if cur<=0 or best-cur>30:
            if be-st>=minl and best>0 and no<mx: out[no,0]=max(0,st-k+1); out[no,1]=be; no+=1
            cur=0.; best=0.; st=i+1; be=i+1
    return no,sh,tot
def main():
    t0=time.time(); G=collections.defaultdict(list); tc={}; fs=sorted(glob.glob('all/*.fa.gz')); W=np.zeros(70000,np.int64); gen={}
    # pass 1: words per genus, kept on disk-free memory by processing genus by genus
    S=[]; H=[]
    for f in fs:
        for h,s in fa(f):
            a=h.split()[0]; t=' '.join(h.split()[1:4])
            if t not in tc:
                x=tid(h[len(a)+1:]); g=up(x,'genus') if x else 0; tc[t]=(x,g or -x-1)
            G[tc[t][1]].append(len(S)); S.append(s); H.append(h)
    print(len(S),'genomes',len(G),'genera',round(time.time()-t0),flush=True)
    A=np.zeros(NB>>3,np.uint8); B=np.zeros(NB>>3,np.uint8)
    for g,ix in G.items():
        parts=[]
        for i in ix:
            s=S[i]
            if len(s)>69000: continue
            wpos(s,K2,W); w=W[:len(s)]; parts.append(np.unique(w[w>=0]))
            if len(parts)>400: parts=[np.unique(np.concatenate(parts))]
        if parts: add(np.unique(np.concatenate(parts)),A,B)
    print('pool',round(time.time()-t0),'fill',float(np.unpackbits(B[:1<<22]).mean()),flush=True)
    out=np.zeros((500,2),np.int64); I=np.frombuffer(b'ACGTN',np.uint8); o=open('novel.jsonl','w'); n=0; sh=open('share.tsv','w')
    for g,ix in G.items():
        seen=np.zeros(0,np.int64)
        for i in sorted(ix,key=lambda i:-len(S[i])):
            s=S[i]; h=H[i]
            if len(s)>69000: continue
            wpos(s,K2,W); r,c,t=runs(W,len(s),B,out,500,150,K2); sh.write(f"{h.split()[0]}\t{len(s)}\t{c/max(1,t):.3f}\t{len(ix)}\t{h[len(h.split()[0])+1:][:80]}\n"); new=[]
            for a,b in out[:r].copy():
                w=W[a+K2-1:b]; w=w[w>=0]; u=np.unique(w)
                if len(u)<100 or len(u)<0.6*len(w): continue           # repeats
                if len(seen) and np.isin(u,seen,assume_unique=True).mean()>0.4: continue   # a sister record of the same genus already gave it
                new.append(u); o.write(json.dumps(dict(acc=h.split()[0],t=h[len(h.split()[0])+1:][:90],L=len(s),a=int(a),b=int(b),gc=round(float(gcf(s)),3),sgc=round(float(gcf(s[a:b])),3),seq=I[s[a:b]].tobytes().decode()))+'\n'); n+=1
            if new: seen=np.unique(np.concatenate([seen]+new))
    print(n,'novel stretches',round(time.time()-t0),'s')
if __name__=='__main__': main()
