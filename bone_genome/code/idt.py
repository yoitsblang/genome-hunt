import sys,json,numpy as np,random
from sw import ident
from seed import fa,rc
K=18
def anchor_ident(q,T,H):
    """find an exact 18-letter anchor, then align around it; returns identity, length"""
    best=(0,0)
    for i in range(0,len(q)-K+1,7):
        hs=H.get(q[i:i+K])
        if not hs: continue
        n,p=hs[0]; t=T[n]
        a=max(0,i-150); b=max(0,p-150)
        q2=q[a:a+700]; t2=t[b:b+700]
        if len(q2)<200 or len(t2)<200: continue
        r=ident(q2,t2,60)
        if r[1]>best[1]: best=r
        if best[1]>400: break
    return best
def index(seqs,step=2):
    H={}
    for n,s in seqs:
        for i in range(0,len(s)-K+1,step):
            w=s[i:i+K]
            if w not in H: H[w]=[(n,i)]
    return H
def two(A,B,nm,n=90):
    T={n2:s for n2,s in B}; H=index(B)
    random.seed(5); P=[]
    for n2,s in random.sample(A,min(n,len(A))):
        for st in range(0,max(1,len(s)-700),900):
            q=s[st:st+700]
            if len(q)<300: continue
            r=anchor_ident(q,T,H)
            if r[1]<250: r=anchor_ident(rc(q),T,H)
            if r[1]>=250: P.append(r[0])
    P=np.array(P)
    if len(P)==0: print(f'{nm}: no region long enough to compare'); return
    print(f'{nm}: {len(P)} regions aligned, identity median {100*np.median(P):.1f}%, 10th-90th {100*np.percentile(P,10):.1f}-{100*np.percentile(P,90):.1f}%')
if __name__=='__main__':
    D=[(n.split()[0],s) for n,s in fa('dom.fa')]
    SR=[(n.split()[0],s) for n,s in fa('SR.fna.gz')]
    J=json.load(open('../lazarus/cases.json')); duck=J['PQ723595.1'][1][15587:19288]
    two(D,SR,'bone organism vs Streptosporangium roseum')
    two([('duck',duck)],D,"duck's bacterial insert vs the bone organism",1)
