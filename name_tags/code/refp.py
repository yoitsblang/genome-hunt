# reference against reference: nearly the same mitochondrion under two different genus names?
import json,re,numpy as np,collections
src=open('bc1.py',encoding='utf8').read(); a,b=src.index('import numpy'),src.index('W=[];G=[];M=[]'); exec(src[a:b]); buf=np.zeros(400000,np.uint32)
R=json.load(open('ref/ref.json')); W=[];G=[];N=np.zeros(len(R),int)
for i,e in enumerate(open('ref/ref.fa').read().split('>')[1:]):
    h,s=e.split('\n',1); s=s.replace('\n',''); n=words(T[np.frombuffer(s.encode(),np.uint8)],buf); w=np.unique(buf[:n]); w=w[(w&7)==0]; N[i]=len(w); W.append(w); G.append(np.full(len(w),i,np.int32))
P=list(W); W=np.concatenate(W); G=np.concatenate(G); o=np.argsort(W,kind='stable'); W=W[o]; G=G[o]; out=[]
fam=lambda r:[x.strip(' .') for x in r['lin'].split(';')]
for i,w in enumerate(P):
    lo=np.searchsorted(W,w); hi=np.searchsorted(W,w,'right'); q=np.concatenate([G[a:b] for a,b in zip(lo,hi)]) if len(w) else np.zeros(0,int)
    c=np.bincount(q,minlength=len(R))
    for j in np.nonzero(c>=.45*max(len(w),1))[0]:
        if j>i and R[i]['org'].split()[0]!=R[j]['org'].split()[0]: out.append((round(float(c[j]/min(N[i],N[j])),2),R[i]['acc'],R[i]['org'],R[j]['acc'],R[j]['org'],len(set(fam(R[i]))&set(fam(R[j]))),fam(R[i])[-2:],fam(R[j])[-2:]))
out.sort(reverse=True); json.dump(out,open('ref/pairs.json','w')); F={x['acc'] for x in json.load(open('ref/k.json'))}; print(len(out))
for x in out:
    if x[1] not in F and x[3] not in F: print(x[0],x[1],x[2],'=',x[3],x[4],x[6][-1],'/',x[7][-1])
