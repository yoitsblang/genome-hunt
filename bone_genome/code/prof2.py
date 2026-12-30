# how deep each contig of the start assembly is covered in each other sample (31-letter words)
import json,sys,os,numpy as np
import json,sys,os,numpy as np,urllib.request,time,concurrent.futures as cf
BASE=os.environ.get('BASE','OQOG01.fa.gz'); OUT=os.environ.get('OUT','prof'); os.makedirs(OUT,exist_ok=True)
sys.path.insert(0,'TOOLS/lib'); import zstandard,numba as nb
from seed import fa
K=31
T=np.full(256,4,np.uint8)
for i,c in enumerate(b'ACGT'): T[c]=i
@nb.njit(cache=True)
def words(a,step,out,own,cid,n):
    m=(1<<62)-1; f=0; r=0; l=0; c=0
    for i in range(len(a)):
        x=a[i]
        if x>3: l=0; continue
        f=((f<<2)|x)&m; r=(r>>2)|((3-x)<<60); l+=1
        if l>=31:
            w=f if f<r else r
            h=(w*0x9E3779B97F4A7C15)&0x7fffffffffffffff
            if (h>>20)%step==0:
                out[n]=w; own[n]=cid; n+=1
    return n
@nb.njit(cache=True)
def hit(a,step,keys,ab,acc):
    m=(1<<62)-1; f=0; r=0; l=0
    for i in range(len(a)):
        x=a[i]
        if x>3: l=0; continue
        f=((f<<2)|x)&m; r=(r>>2)|((3-x)<<60); l+=1
        if l>=31:
            w=f if f<r else r
            h=(w*0x9E3779B97F4A7C15)&0x7fffffffffffffff
            if (h>>20)%step==0:
                j=np.searchsorted(keys,w)
                if j<len(keys) and keys[j]==w: acc[j]+=ab
STEP=4
def base(f,minlen=1000):
    N=[];S=[]
    for n,s in fa(f):
        if len(s)>=minlen: N.append(n); S.append(s)
    tot=sum(map(len,S)); out=np.empty(tot,np.int64); own=np.empty(tot,np.int32); n=0
    for i,s in enumerate(S): n=words(T[np.frombuffer(s.encode(),np.uint8)],STEP,out,own,i,n)
    o=np.argsort(out[:n],kind='stable'); k=out[:n][o]; w=own[:n][o]
    u=np.ones(n,bool); u[1:]&=k[1:]!=k[:-1]; u[:-1]&=k[1:]!=k[:-1]      # words that occur once in the assembly
    return N,S,k[u],w[u]
def one(r,keys,own,nc):
    fn=f'{OUT}/{r}.npy'
    if os.path.exists(fn): return r,'have'
    for t in range(3):
        try:
            acc=np.zeros(len(keys),np.float32); q=urllib.request.urlopen(f'https://s3.amazonaws.com/logan-pub/c/{r}/{r}.contigs.fa.zst',timeout=60)
            rd=zstandard.ZstdDecompressor().stream_reader(q,read_across_frames=True); rest=b''; ab=0.; seq=[]
            def go():
                if seq: hit(T[np.frombuffer(b''.join(seq),np.uint8)],STEP,keys,ab,acc)
            while 1:
                b=rd.read(1<<22)
                if not b: break
                L=(rest+b).split(b'\n'); rest=L.pop()
                for l in L:
                    if l[:1]==b'>': go(); seq=[]; ab=float(l.split(b'ka:f:')[1].split()[0])
                    else: seq.append(l.strip())
            if rest: seq.append(rest.strip())
            go()
            n=np.bincount(own,minlength=nc); s=np.bincount(own,weights=np.minimum(acc,1e6),minlength=nc); p=np.bincount(own,weights=acc>0,minlength=nc)
            np.save(fn,np.stack([n,s,p]).astype(np.float32)); return r,round(float((acc>0).mean()),4)
        except Exception as e: err=e; time.sleep(5)
    return r,repr(err)[:80]
if __name__=='__main__':
    lo,hi,w=float(sys.argv[1])*1e6,float(sys.argv[2])*1e6,int(sys.argv[3])
    N,S,keys,own=base(BASE); print(len(N),'contigs',len(keys),'words',flush=True)
    R=[x for x in json.load(open('runs.json')) if lo<=x[3]<hi and os.path.exists('prof/'+x[0]+'.npy')]; print(len(R),'runs',sum(x[3] for x in R)/1e6,'MB',flush=True); t=time.time()
    with cf.ThreadPoolExecutor(w) as p:
        for r in p.map(lambda x:one(x[0],keys,own,len(N)),R): print(*r,round(time.time()-t),flush=True)
