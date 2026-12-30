# judge every record with the barcode library -> judge.json
import numpy as np,json,gzip,re,glob,time,collections
from numba import njit
z=np.load('bhits.npz'); D=json.load(open('bnames.json')); M=D['M']; NM=D['names']; R={r['acc']:r for r in json.load(open('cmpmt2.json'))}; X=json.load(open('linmt.json'))
def tax(h):
    m=re.search(r'o:([^,]*)_\d+,f:([^,]*)_\d+,g:([^,]*)_\d+,s:(.*)_(\d+);?$',h); return m.groups() if m else ('','','','','')
TX=[tax(h) for h,_ in NM]; o=np.lexsort((-z['s'],z['g'])); b,g,s=z['b'][o],z['g'][o],z['s'][o]; st=np.searchsorted(g,np.arange(len(M)+1))
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2]); own={}
for a in M: own[a]=(sp2(R[a]['org']),str(X['tx'][a][0]) if a in X['tx'] else '')
want=collections.defaultdict(list); 
for a,(n,t) in own.items(): want[n].append(a); want['#'+t].append(a)
OB=collections.defaultdict(list); h=None; p=[]
def flush(h,p):
    if not h: return
    m=re.search(r's:(.*)_(\d+);?$',h)
    if not m: return
    n=sp2(m[1]); k=set(want.get(n,()))|set(want.get('#'+m[2],()))
    if k:
        q=''.join(p)
        for a in k: OB[a].append((h.split('.<')[0].split('.>')[0].split(';')[0][:16],q))
for l in gzip.open('midori_uniq.fa.gz','rt'):
    if l[0]=='>': flush(h,p); h=l[1:].strip(); p=[]
    else: p.append(l.strip())
flush(h,p); print('own species has barcodes:',len(OB),'of',len(M),flush=True)
S={}
for f in glob.glob('fa/mt_*.fa'):
    for e in open(f).read().split('>')[1:]: h,q=e.split('\n',1); S[h.split(' ',1)[0]]=re.sub(r'\s','',q).upper()
T=np.full(256,4,np.uint8)
for i,c in enumerate('ACGT'): T[ord(c)]=i
enc=lambda x:T[np.frombuffer(x.encode(),np.uint8)]
@njit
def idw(q,D,head,nxt,W):
    K=9; tot=0; mat=0; V=np.zeros(len(D)+len(q)+2,np.int32)
    for w in range(0,len(q)-W+1,W):
        lst=[]; bd=0; bv=0
        for i in range(w,w+W-K+1):
            c=0; ok=True
            for j in range(K):
                if q[i+j]>3: ok=False; break
                c=c*4+q[i+j]
            if not ok: continue
            x=head[c]
            while x>=0:
                d=x-i+len(q); V[d]+=1; lst.append(d)
                if V[d]>bv: bv=V[d]; bd=d
                x=nxt[x]
        for d in lst: V[d]=0
        n=0
        for i in range(w,w+W):
            if q[i]<4: n+=1
        if n<W*.8: continue
        tot+=n
        if bv>=2:
            for i in range(w,w+W):
                x=bd-len(q)+i
                if 0<=x<len(D) and q[i]<4 and q[i]==D[x]: mat+=1
        else: mat+=n*0.25
    return mat,tot
@njit
def index(D):
    K=9; head=np.full(4**9,-1,np.int32); nxt=np.full(len(D),-1,np.int32)
    for i in range(len(D)-K+1):
        c=0; ok=True
        for j in range(K):
            if D[i+j]>3: ok=False; break
            c=c*4+D[i+j]
        if ok: nxt[i]=head[c]; head[c]=i
    return head,nxt
rc=str.maketrans('ACGTRYKMSWBDHVN','TGCAYRMKSWVHDBN')
def ident(codes,mt):
    Dm=enc(mt+mt[:1500]); hd,nx=index(Dm); out=[]
    for a,q in codes:
        if len(q)<300: continue
        q=q[:1600]; best=0
        for x in (q,q.translate(rc)[::-1]):
            m,t=idw(enc(x),Dm,hd,nx,100)
            if t>=300: best=max(best,m/t)
        out.append((round(100*best,1),a))
    return sorted(out,reverse=True)
out=[]; t0=time.time()
for i,a in enumerate(M):
    n,t=own[a]; h=[(TX[b[k]],float(s[k]),NM[b[k]][0].split('.<')[0].split('.>')[0].split(';')[0][:16],b[k]) for k in range(st[i],st[i+1])]; isown=lambda x:sp2(x[3])==n or x[4]==t
    so=max([x[1] for x in h if isown(x[0])] or [0]); r=dict(acc=a,org=R[a]['org'],fam=R[a]['fam'],order=R[a]['order'],cls=R[a]['cls'],date=R[a]['date'],len=R[a]['len'],n_own=len(OB.get(a,())),own_share=round(so,3)); top=next((x for x in h if not isown(x[0]) and re.search(r'^[A-Z][a-z]+ [a-z]{3,}',x[0][3]) and ' sp.' not in x[0][3]),None)
    if top: r.update(top=top[0][3],top_fam=top[0][1],top_order=top[0][0],top_share=round(top[1],3))
    if so<.6:
        r['own_id']=[x[0] for x in ident(OB.get(a,[])[:12],S[a])][:12]
        if top: r['top_id']=[x for x in ident([(x[2],NM[x[3]][1]) for x in h if x[0][3]==top[0][3]][:6],S[a])][:3]
    out.append(r)
json.dump(out,open('judge.json','w')); print(len(out),round(time.time()-t0),'s','own fits',sum(r['own_share']>=.6 for r in out),'no own barcode',sum(r['n_own']==0 for r in out))
