# same species in different skeletons and places?
import json,numpy as np,random,sys
from sw import ident
from seed import fa,rc
K=18
def idx(seqs,step=3):
    H={}
    for n,s in seqs:
        for i in range(0,len(s)-K+1,step):
            w=s[i:i+K]
            if w not in H: H[w]=(n,i)
    return H
def anch(q,T,H):
    best=(0,0)
    for i in range(0,len(q)-K+1,7):
        h=H.get(q[i:i+K])
        if not h: continue
        n,p=h; t=T[n]; a=max(0,i-150); b=max(0,p-150)
        r=ident(q[a:a+700],t[b:b+700],60)
        if r[1]>best[1]: best=r
        if best[1]>400: break
    return best
def cmpset(A,B,nm,n=70,step=900):
    T={x:s for x,s in B}; H=idx(B); P=[]
    random.seed(4)
    for x,s in random.sample(A,min(n,len(A))):
        for st in range(0,max(1,len(s)-700),step):
            q=s[st:st+700]
            if len(q)<400: continue
            r=anch(q,T,H)
            if r[1]<250: r=anch(rc(q),T,H)
            if r[1]>=250: P.append(r[0])
    if not P: print(f'{nm}: nothing long enough aligned'); return
    P=np.array(P); print(f'{nm}: {len(P)} regions, identity median {100*np.median(P):.1f}%, 10th-90th {100*np.percentile(P,10):.1f}-{100*np.percentile(P,90):.1f}%',flush=True)
D=[(n.split()[0],s) for n,s in fa('dom.fa')]
B2=[(n.split()[0],s) for n,s in fa('bin2.fa')]
J=json.load(open('../lazarus/cases.json'))
duck=J['PQ723595.1'][1][15587:19288]
# the duck's insert, in short windows so more of it is covered
T={x:s for x,s in D}; H=idx(D,2); P=[]
for st in range(0,len(duck)-350,175):
    q=duck[st:st+500]
    r=anch(q,T,H)
    if r[1]<200: r=anch(rc(q),T,H)
    if r[1]>=200: P.append(r[0])
print(f"duck's insert vs horse-bone organism: {len(P)} of {len(range(0,len(duck)-350,175))} windows aligned, identity median {100*np.median(P):.1f}%" if P else 'duck: none')
cmpset(D,B2,'horse bone (Eurasia) vs human dental calculus (Britain)')
