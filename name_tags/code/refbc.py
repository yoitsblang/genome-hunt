# 1.88 million CO1 barcodes against the 16,018 animal reference mitochondria (NCBI RefSeq)
import numpy as np,gzip,json,re,time,collections
src=open('bc1.py',encoding='utf8').read(); a,b=src.index('import numpy'),src.index('W=[];G=[];M=[]'); exec(src[a:b])
exec(src[src.index('@njit\ndef look'):src.index('C=np.zeros(len(M)')])
buf=np.zeros(400000,np.uint32); R=json.load(open('ref/ref.json')); M=[r['acc'] for r in R]; W=[];G=[]
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2])
for i,e in enumerate(open('ref/ref.fa').read().split('>')[1:]):
    h,s=e.split('\n',1); s=s.replace('\n',''); n=words(T[np.frombuffer(s.encode(),np.uint8)],buf); w=np.unique(buf[:n]); W.append(w.copy()); G.append(np.full(len(w),i,np.int32))
W=np.concatenate(W); G=np.concatenate(G); o=np.argsort(W,kind='stable'); W=W[o]; G=G[o]; pre=np.searchsorted(W,np.arange(2**24+1,dtype=np.uint64)<<np.uint64(8)).astype(np.int64); print('index',len(W),flush=True)
own=collections.defaultdict(list); tx=collections.defaultdict(list); srcacc=[]
for i,r in enumerate(R):
    own[sp2(r['org'])].append(i); tx[r['taxid']].append(i); m=re.search(r'(?:identical to|derived from) ([A-Z]+_?\d+)',r['com']); srcacc.append(m.group(1) if m else '')
C=np.zeros(len(M),np.int32); tou=np.zeros(len(M),np.int32); hg=np.zeros(len(M),np.int32); hs=np.zeros(len(M),np.float32); t0=time.time(); nb=0
look(np.zeros(1,np.uint32),1,W,G,pre,C,tou); C[:]=0
HIT=collections.defaultdict(list); OWN=collections.defaultdict(list)
def recs():
    h=None; p=[]
    for l in gzip.open('midori_uniq.fa.gz','rt'):
        if l[0]=='>':
            if h: yield h,''.join(p)
            h=l[1:].strip(); p=[]
        else: p.append(l.strip())
    yield h,''.join(p)
for h,l in recs():
    nb+=1; n=words(T[np.frombuffer(l.encode(),np.uint8)],buf)
    if n<60: continue
    m=re.search(r'f:([^,]*)_\d+,g:([^,]*)_\d+,s:(.*)_(\d+);?$',h)
    if not m: continue
    fam,gen,sp,t=m.groups(); ac=h.split('.')[0]; nt=look(buf,n,W,G,pre,C,tou); k=coll(C,tou,nt,n,hg,hs); d={int(hg[j]):round(float(hs[j]),3) for j in range(k)}
    for i,v in d.items():
        if v>=.5 and ac!=srcacc[i]: HIT[i].append((v,fam,gen,sp,ac))
    for i in set(own.get(sp2(sp),()))|set(tx.get(t,())):
        if ac!=srcacc[i]: OWN[i].append((d.get(i,0),ac))
    if nb%400000==0: print(nb,round(time.time()-t0),'s',flush=True)
json.dump(dict(HIT={M[i]:sorted(v,reverse=True)[:60] for i,v in HIT.items()},OWN={M[i]:sorted(v,reverse=True)[:60] for i,v in OWN.items()},nown={M[i]:len(v) for i,v in OWN.items()}),open('ref/bc.json','w')); print('done',nb,len(HIT),len(OWN),round(time.time()-t0),'s')
