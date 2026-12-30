# sensitivity: pieces of 20 bacterial genomes whose own proteins are hidden from the library
import json,random,gzip,math,collections,numpy as np,bx
from bx import *
hold=json.load(open('hold.json')); G=json.load(open('bac/list.json')); names=json.load(open('bxnames.json')); z=np.load('bxdb.npz'); D=z['D'].copy(); st=z['st']; kd=z['kind']; hn={G[h][0] for h in hold}; gen={n.split()[0] for n in hn}
en=np.append(st[1:],len(D)); hid=0
for i,n in enumerate(names):
    o=n.split(' | ')[-1]
    if kd[i]==0 and o.split()[0] in gen: D[st[i]:en[i]]=20; hid+=1
print('hidden proteins',hid,'genera',sorted(gen)); split=int(st[np.argmax(kd==1)]); off,P=index(D,5); bit=lambda s:(0.318*s+2.01)/0.6931; random.seed(4)
C=[max((''.join(r.split('\n')[1:]).upper() for r in gzip.open(f'bac/{h}.fna.gz','rt').read().split('>')[1:]),key=len) for h in hold]
def one(s):
    best=np.zeros((2,4),np.int64); fr=[0,0]
    for f in range(6):
        t=(s if f<3 else rc(s))[f%3:]; b0=best.copy(); search(tr(t),D,off,P,5,S,split,best)
        for x in(0,1):
            if best[x,0]>b0[x,0]: fr[x]=f
    a,b=int(best[0,1]),int(best[0,2]); q=tr((s if fr[0]<3 else rc(s))[fr[0]%3:])[a:b]; c=collections.Counter(q.tolist()); e=-sum(n/max(1,len(q))*math.log2(n/len(q)) for n in c.values()) if len(q) else 0
    return bit(best[0,0])>=60 and bit(best[0,0])>=bit(best[1,0])+15 and e>=3.2
for ln in (200,300,500,1000,2000):
    r=[one(g[p:p+ln]) for g in C for p in random.sample(range(len(g)-ln),12)]; print(ln,'letters: found',round(sum(r)/len(r),2),'of',len(r),flush=True)
B=json.load(open('bx.json')); F=[json.loads(l) for l in open('flag.jsonl')]
